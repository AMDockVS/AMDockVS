"""Run actual AMDockVS IPC imports with and without Strata ranges on the same input."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import random
from statistics import median
import tempfile
from time import perf_counter
from unittest.mock import patch

import numpy as np

from ms_flow.core.data import catalog, container, shard
from ms_flow.strata import RecordRanges

from amdockvs.runtime import AMDockVSRuntime


def measure(root, files, size, strata, seed):
    for key in ("HOME", "MOLSUITE_HOME", "AMDOCK_HOME"):
        os.environ[key] = str(root / key)
    os.environ["AMDOCK_OFFLINE"] = "1"
    rt = AMDockVSRuntime()
    try:
        rt.create_project(name="bench", folder=root / "project")
        db = rt.workspace.project_db
        writer = catalog.ContainerWriter.commit_parts
        commits = []

        def measured_commit(self, receipts, **options):
            then = perf_counter()
            result = writer(self, receipts, **options)
            commits.append((len(result), (perf_counter() - then) * 1000))
            return result

        before = perf_counter()
        with patch.object(catalog.ContainerWriter, "commit_parts", measured_commit):
            jobs = rt.loader.shard_ligands(files, shard_size=size, strata=strata)
            done = rt.wait_for_jobs(jobs, timeout_s=600)
        import_ms = (perf_counter() - before) * 1000
        assert all(str(job.status).endswith("completed") for job in done.values()), done
        assert commits
        then = perf_counter()
        index = rt.shards.molecule_index()
        open_ms = (perf_counter() - then) * 1000
        rng = random.Random(seed)
        pages = []
        ids = []
        for _ in range(500):
            offset = rng.randrange(index.total - 199)
            then = perf_counter()
            rows = index.page(offset, 200)
            pages.append((perf_counter() - then) * 1000)
            assert len(rows) == 200
            if strata:
                assert all(row.strata_id is not None for row in rows)
                ids.append(rows[0])
        points = []
        for row in ids:
            then = perf_counter()
            found = index.by_strata_id(row.strata_id)
            points.append((perf_counter() - then) * 1000)
            assert found == row
        # Audit complete content in logical order. Worker completion may change physical order.
        digest = sha256()
        groups = sorted(catalog.shards(db, whole=True), key=lambda row: (row["scope"], row["base_id"]))
        then = perf_counter()
        total = 0
        for path in {group["path"] for group in groups}:
            info, table = container.read_index_table(path)
            assert "last_record_id" not in table.column_names and "published_ids" not in table.column_names
            for batch in container.iter_tables(path, info, table.to_pylist(), ["record"]):
                total += batch.num_rows - batch["record"].null_count
        scan_ms = (perf_counter() - then) * 1000
        assert total == index.total
        for group in groups:
            table = shard.read_rows(group["path"], [group["shard_index"]], ["id", "record"])
            digest.update(str(group["scope"]).encode() + b"\0")
            for source_id, raw in zip(table["id"].to_pylist(), table["record"].to_pylist(), strict=True):
                digest.update(source_id.to_bytes(8, "little"))
                data = (raw.encode() if isinstance(raw, str) else raw) or b""
                digest.update(len(data).to_bytes(4, "little") + data)
        ranges = RecordRanges(db)
        assert bool(ranges.source(1)) == strata
        with db.engine.connect() as conn:
            tables = {r[0] for r in conn.exec_driver_sql("SELECT name FROM sqlite_master WHERE type='table'")}
            count = conn.exec_driver_sql("SELECT count(*) FROM ms_strata_ranges").scalar() if strata else 0
            assert ("ms_strata_ranges" in tables) == strata
            if strata:
                assert [r[1] for r in conn.exec_driver_sql("PRAGMA table_info(ms_strata_ranges)")] == [
                    "first_id", "scope", "start", "stop",
                ]
        return dict(mode="strata" if strata else "ipc", size=size, records=total, shards=len(groups),
                    commits=len(commits), largest_commit=max(n for n, _ in commits),
                    commit_ms=round(sum(ms for _, ms in commits), 3),
                    commit_p95_ms=round(float(np.percentile([ms for _, ms in commits], 95)), 3),
                    import_ms=round(import_ms, 3), snapshot_ms=round(open_ms, 3), scan_ms=round(scan_ms, 3),
                    page_p50_ms=round(median(pages), 3), page_p95_ms=round(float(np.percentile(pages, 95)), 3),
                    point_p95_ms=round(float(np.percentile(points, 95)), 3) if points else None,
                    ranges=count, sha256=digest.hexdigest())
    finally:
        rt.shutdown()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="+", type=Path)
    parser.add_argument("--sizes", nargs="+", type=int, default=[256])
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args()
    for size in args.sizes:
        for rep in range(args.repeat):
            modes = [False, True] if rep % 2 else [True, False]
            expected = None
            for strata in modes:
                with tempfile.TemporaryDirectory(prefix="bench-strata-") as tmp:
                    result = measure(Path(tmp), [p.resolve() for p in args.input], size, strata, rep + 41)
                if expected is None:
                    expected = result["sha256"]
                assert result["sha256"] == expected
                print(json.dumps(dict(rep=rep, **result)), flush=True)


if __name__ == "__main__":
    main()
