"""Comprehensive Strata v2 benchmark suite.

Compares:
1. Payload storage: classic Volumes vs Strata Payloads v2 (packed Payload and PayloadGroup)
   on both large structures (400 x ~195 KB PDBs) and small high-frequency commits
   (100 commits x 10 x 256 B), including concurrent SQLite write-lock contention.
2. All 4 active storage modes via ``ms_flow.strata.CollectionStore``:
   ``sqlite``, ``sqlite+volumes``, ``ipc``, and ``strata``.
3. ``ShardMoleculeIndex`` lookup latency: O(1) ``by_entity_id`` vs ``by_strata_id`` across
   16 containers (container #1, #8, #16).
4. QSAR ``shard_predictions``: batched container reads vs N+1 per-shard reads (1,000 shards).
5. Incremental small-commit scaling (1,000 small appends to a Strata container + index cache).

Run with:
    PYTHONPATH=src:../ms_flow/src:../ms_components/src \\
        /home/mario/programs/miniconda3/envs/MSDD_312/bin/python \\
        test/benchmarks/bench_strata_v2.py
"""

from __future__ import annotations

import json
import random
import tempfile
import threading
import time
from pathlib import Path

import pyarrow as pa
import sqlalchemy as sa
from pydantic import BaseModel

from ms_flow.core.data import catalog, container, shard as shard_mod
from ms_flow.core.data.shard import Serializer, ShardWriter
from ms_flow.core.database import ProjectStore
from ms_flow.payloads import Payload, PayloadGroup
from ms_flow.strata import CollectionStore, configure_project, reserve


class _BenchLigandModel(BaseModel):
    id: int
    name: str
    smiles: str
    mw: float
    logp: float
    score: float
    blob: bytes | None


def _pct(values: list[float], p: float) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    idx = min(len(ordered) - 1, max(0, int(round((p / 100.0) * (len(ordered) - 1)))))
    return ordered[idx]


def _dir_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


def _synthetic_pdb(seed: int, n_atoms: int = 2400) -> bytes:
    rng = random.Random(seed)
    lines = [f"HEADER    SYNTHETIC BENCH {seed:04d}"]
    for i in range(1, n_atoms + 1):
        x = rng.uniform(-30.0, 30.0)
        y = rng.uniform(-30.0, 30.0)
        z = rng.uniform(-30.0, 30.0)
        lines.append(
            f"ATOM  {i:5d}  CA  ALA A{(i % 999) + 1:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C"
        )
    lines.append("END")
    return ("\n".join(lines) + "\n").encode("ascii")


def _probe_sqlite_lock(db: ProjectStore, stop: threading.Event, samples_ms: list[float]) -> None:
    while not stop.is_set():
        t0 = time.perf_counter()
        try:
            with db.engine.begin() as conn:
                conn.exec_driver_sql("INSERT OR REPLACE INTO _bench_probe (id, v) VALUES (1, 1)")
        except Exception:
            pass
        samples_ms.append((time.perf_counter() - t0) * 1000.0)
        time.sleep(0.002)


def _setup_payload_db(root: Path, mode: str) -> ProjectStore:
    db = ProjectStore.open_at(root / "project.db")
    with db.engine.begin() as conn:
        conn.exec_driver_sql("CREATE TABLE IF NOT EXISTS _bench_probe (id INTEGER PRIMARY KEY, v INTEGER)")
        conn.exec_driver_sql(
            "CREATE TABLE IF NOT EXISTS bench_refs (id INTEGER PRIMARY KEY, pid INTEGER REFERENCES ms_payloads(id))"
        )
    if mode != "volumes":
        configure_project(
            db,
            directory="data",
            payloads={
                "default": ("payloads", 64, 64 * 1024 * 1024),
                "receptors": ("receptors", 64, 64 * 1024 * 1024),
                "small": ("small", 256, 32 * 1024 * 1024),
            },
        )
    return db


def bench_payloads_large(n_items: int = 400) -> dict[str, dict[str, float]]:
    pdbs = [_synthetic_pdb(i) for i in range(n_items)]
    raw_mb = sum(len(b) for b in pdbs) / (1024 * 1024)
    results: dict[str, dict[str, float]] = {}

    for mode in ("volumes", "strata_packed", "strata_group"):
        with tempfile.TemporaryDirectory(prefix=f"bench_{mode}_") as td:
            root = Path(td)
            db = _setup_payload_db(root, mode)
            try:
                batch_size = 16
                prepared_batches = []
                for start in range(0, n_items, batch_size):
                    chunk = pdbs[start : start + batch_size]
                    if mode == "strata_group":
                        group = PayloadGroup("pdb", "receptors")
                        for b in chunk:
                            group.add(b)
                        group._packed = group.packed()
                        prepared_batches.append([group])
                    else:
                        prepared_batches.append([Payload(b, "pdb", "receptors").packed() for b in chunk])

                stop = threading.Event()
                waits_ms: list[float] = []
                probe = threading.Thread(target=_probe_sqlite_lock, args=(db, stop, waits_ms), daemon=True)
                probe.start()
                try:
                    t0 = time.perf_counter()
                    ids: list[int] = []
                    for items in prepared_batches:
                        with db.get_session() as session:
                            written = db.payloads.put(session, items)
                            session.connection().execute(
                                sa.text("INSERT INTO bench_refs (pid) VALUES (:pid)"),
                                [{"pid": pid} for pid in written],
                            )
                            session.commit()
                        ids.extend(written)
                    write_s = time.perf_counter() - t0
                finally:
                    stop.set()
                    probe.join(timeout=5)

                rng = random.Random(42)
                sample_ids = [rng.choice(ids) for _ in range(80)]
                get_ms: list[float] = []
                for pid in sample_ids:
                    g0 = time.perf_counter()
                    got = db.payloads.get(pid)
                    get_ms.append((time.perf_counter() - g0) * 1000.0)
                    assert got is not None

                batch_ids = rng.sample(ids, 64)
                gm0 = time.perf_counter()
                got_many = db.payloads.get_many(batch_ids)
                get_many_ms = (time.perf_counter() - gm0) * 1000.0
                assert len(got_many) == 64

                loc_ms: list[float] = []
                if mode != "volumes":
                    for _ in range(30):
                        loc_ids = rng.sample(ids, 20)
                        l0 = time.perf_counter()
                        locs = db.payloads.locations(loc_ids)
                        loc_ms.append((time.perf_counter() - l0) * 1000.0)
                        assert len(locs) == 20

                disk_before_mb = _dir_bytes(root) / (1024 * 1024)

                # Delete half the references, release unreferenced payloads, seal active files, and compact()
                drop_ids = list(ids[::2])
                with db.get_session() as session:
                    session.connection().execute(
                        sa.text("DELETE FROM bench_refs WHERE pid IN :pids").bindparams(
                            sa.bindparam("pids", expanding=True)
                        ),
                        {"pids": drop_ids},
                    )
                    session.commit()
                db.payloads.release(drop_ids)
                with db.engine.begin() as conn:
                    conn.exec_driver_sql("UPDATE ms_volumes SET state='sealed' WHERE state='active'")
                c0 = time.perf_counter()
                compact_stats = db.payloads.compact(min_dead=0.2)
                compact_s = time.perf_counter() - c0
                disk_after_mb = _dir_bytes(root) / (1024 * 1024)

                survivors = ids[1::2][:20]
                assert len(db.payloads.get_many(survivors)) == len(survivors)

                results[mode] = {
                    "raw_mb": round(raw_mb, 2),
                    "write_s": round(write_s, 4),
                    "sqlite_wait_p50_ms": round(_pct(waits_ms, 50), 2),
                    "sqlite_wait_p95_ms": round(_pct(waits_ms, 95), 2),
                    "sqlite_wait_max_ms": round(max(waits_ms) if waits_ms else 0.0, 2),
                    "get_p50_ms": round(_pct(get_ms, 50), 3),
                    "get_p95_ms": round(_pct(get_ms, 95), 3),
                    "get_many_64_ms": round(get_many_ms, 3),
                    "locations_20_p50_ms": round(_pct(loc_ms, 50), 3),
                    "locations_20_p95_ms": round(_pct(loc_ms, 95), 3),
                    "compact_s": round(compact_s, 4),
                    "disk_before_mb": round(disk_before_mb, 2),
                    "disk_after_mb": round(disk_after_mb, 2),
                }
            finally:
                db.payloads.close()
                db.dispose()
    return results


def bench_payloads_small(n_commits: int = 100, per_commit: int = 10) -> dict[str, dict[str, float]]:
    blobs = [f"fp-{i:06d}-".encode() + (b"x" * 246) for i in range(n_commits * per_commit)]
    results: dict[str, dict[str, float]] = {}

    for mode in ("volumes", "strata"):
        with tempfile.TemporaryDirectory(prefix=f"bench_small_{mode}_") as td:
            root = Path(td)
            db = _setup_payload_db(root, mode)
            try:
                t0 = time.perf_counter()
                ids: list[int] = []
                for c in range(n_commits):
                    chunk = blobs[c * per_commit : (c + 1) * per_commit]
                    items = [Payload(b, "bin", "small") for b in chunk]
                    with db.get_session() as session:
                        written = db.payloads.put(session, items)
                        session.commit()
                    ids.extend(written)
                write_s = time.perf_counter() - t0

                rng = random.Random(7)
                sample_ids = [rng.choice(ids) for _ in range(100)]
                get_ms: list[float] = []
                for pid in sample_ids:
                    g0 = time.perf_counter()
                    assert db.payloads.get(pid) is not None
                    get_ms.append((time.perf_counter() - g0) * 1000.0)

                gm0 = time.perf_counter()
                assert len(db.payloads.get_many(rng.sample(ids, 64))) == 64
                get_many_ms = (time.perf_counter() - gm0) * 1000.0

                loc_ms: list[float] = []
                if mode != "volumes":
                    for _ in range(30):
                        l0 = time.perf_counter()
                        assert len(db.payloads.locations(rng.sample(ids, 20))) == 20
                        loc_ms.append((time.perf_counter() - l0) * 1000.0)

                results[mode] = {
                    "write_s": round(write_s, 4),
                    "get_p50_ms": round(_pct(get_ms, 50), 3),
                    "get_p95_ms": round(_pct(get_ms, 95), 3),
                    "get_many_64_ms": round(get_many_ms, 3),
                    "locations_20_p50_ms": round(_pct(loc_ms, 50), 3),
                    "disk_kb": round(_dir_bytes(root) / 1024.0, 1),
                }
            finally:
                db.payloads.close()
                db.dispose()
    return results


def bench_four_storage_modes(n_batches: int = 10, batch_rows: int = 2000) -> dict[str, dict[str, float]]:
    sample_blob = b"ATOM      1  CA  ALA A   1      10.000  11.000  12.000  1.00 20.00           C\n" * 4
    results: dict[str, dict[str, float]] = {}

    for mode in ("sqlite", "sqlite+volumes", "ipc", "strata"):
        with tempfile.TemporaryDirectory(prefix=f"bench_mode_{mode.replace('+', '_')}_") as td:
            root = Path(td)
            with CollectionStore(root, mode=mode) as store:
                col = store.create_collection("ligands", model=_BenchLigandModel, records_per_shard=500, immutable=True)
                batches = [
                    pa.table(
                        {
                            "id": list(range(b * batch_rows, (b + 1) * batch_rows)),
                            "name": [f"lig_{b}_{i}" for i in range(batch_rows)],
                            "smiles": ["CC(=O)Oc1ccccc1C(=O)O"] * batch_rows,
                            "mw": [180.16 + (i % 50) * 0.1 for i in range(batch_rows)],
                            "logp": [1.2 + (i % 30) * 0.05 for i in range(batch_rows)],
                            "score": [-7.5 - (i % 40) * 0.1 for i in range(batch_rows)],
                            "blob": [sample_blob if i % 4 == 0 else None for i in range(batch_rows)],
                        },
                        schema=col.schema,
                    )
                    for b in range(n_batches)
                ]
                t0 = time.perf_counter()
                for tbl in batches:
                    col.append(tbl)
                append_s = time.perf_counter() - t0

                r0 = time.perf_counter()
                full = col.read()
                read_full_ms = (time.perf_counter() - r0) * 1000.0
                assert full.num_rows == n_batches * batch_rows

                p0 = time.perf_counter()
                proj = col.read(columns=["id", "score"])
                read_proj_ms = (time.perf_counter() - p0) * 1000.0
                assert proj.num_rows == n_batches * batch_rows and proj.num_columns == 2

                results[mode] = {
                    "rows": n_batches * batch_rows,
                    "append_s": round(append_s, 4),
                    "read_full_ms": round(read_full_ms, 2),
                    "read_2col_ms": round(read_proj_ms, 2),
                    "disk_mb": round(_dir_bytes(root) / (1024 * 1024), 2),
                }
    return results


def bench_entity_id_vs_strata_id(
    n_containers: int = 16,
    shards_per_container: int = 8,
    rows_per_shard: int = 64,
) -> dict[str, dict[str, float]]:
    from amdockvs.core.constants import ShardKind
    from amdockvs.molecules.shard_browser import ShardMoleculeIndex

    with tempfile.TemporaryDirectory(prefix="bench_entity_id_") as td:
        root = Path(td)
        db = ProjectStore.open_at(root / "project.db")
        try:
            with db.engine.begin() as conn:
                conn.exec_driver_sql(
                    "CREATE TABLE IF NOT EXISTS amd_import_batches (id INTEGER PRIMARY KEY, source TEXT, format TEXT)"
                )
                for c_idx in range(n_containers):
                    conn.exec_driver_sql(
                        "INSERT INTO amd_import_batches (id, source, format) VALUES (?, ?, ?)",
                        (c_idx + 1, f"bench_{c_idx + 1}.smi", "smiles"),
                    )
            gen = catalog.create_generation(db, step="import")
            catalog.activate_generation(db, gen)
            probe_targets: dict[int, tuple[int, int]] = {}
            next_base = 0
            for c_idx in range(n_containers):
                scope = c_idx + 1
                cpath = root / "data" / "ligands" / "v1" / "0000" / f"c{c_idx + 1:06d}.arrows"
                cpath.parent.mkdir(parents=True, exist_ok=True)
                local_base = 0
                with ShardWriter(
                    cpath,
                    dataset_id=None,
                    shard_id=0,
                    base_id=0,
                    kind=ShardKind.SMILES,
                    serializer=Serializer.UTF8,
                    slot_count=shards_per_container * rows_per_shard,
                    scope=scope,
                ) as writer:
                    for _s_idx in range(shards_per_container):
                        base = local_base
                        for rid in range(base, base + rows_per_shard):
                            writer.add(rid, f"CCO mol_{scope}_{rid}".encode("utf-8"))
                        writer.end_group(scope=scope, base_id=base, slot_count=rows_per_shard)
                        local_base += rows_per_shard
                catalog.add_file(db, cpath, generation_id=gen)
                reserve(db, scope, shards_per_container * rows_per_shard)

            index = ShardMoleculeIndex(db)
            assert index.total == n_containers * shards_per_container * rows_per_shard
            for ordinal in (1, n_containers // 2, n_containers):
                row_pos = (ordinal - 1) * shards_per_container * rows_per_shard + rows_per_shard + 7
                row = index.page(row_pos, 1)[0]
                probe_targets[ordinal] = (row.entity_id, row.strata_id)

            out: dict[str, dict[str, float]] = {}
            for ordinal, (eid, sid) in probe_targets.items():
                e_times: list[float] = []
                s_times: list[float] = []
                for _ in range(30):
                    index._load.cache_clear()
                    t0 = time.perf_counter()
                    r1 = index.by_entity_id(eid)
                    e_times.append((time.perf_counter() - t0) * 1000.0)
                    assert r1 is not None and r1.entity_id == eid

                    index._load.cache_clear()
                    t1 = time.perf_counter()
                    r2 = index.by_strata_id(sid)
                    s_times.append((time.perf_counter() - t1) * 1000.0)
                    assert r2 is not None and r2.strata_id == sid

                out[f"container_{ordinal}"] = {
                    "by_entity_id_cold_p50_ms": round(_pct(e_times, 50), 3),
                    "by_strata_id_cold_p50_ms": round(_pct(s_times, 50), 3),
                }
            warm_e: list[float] = []
            for _ in range(200):
                eid, _ = probe_targets[n_containers]
                t0 = time.perf_counter()
                assert index.by_entity_id(eid) is not None
                warm_e.append((time.perf_counter() - t0) * 1000.0)
            out["warm_cache"] = {
                "by_entity_id_warm_p50_ms": round(_pct(warm_e, 50), 4),
            }
            return out
        finally:
            db.payloads.close()
            db.dispose()


def bench_qsar_batched_vs_n_plus_1(n_shards: int = 1000, rows_per_shard: int = 32) -> dict[str, float]:
    with tempfile.TemporaryDirectory(prefix="bench_qsar_") as td:
        root = Path(td)
        cpath = root / "preds.arrows"
        schema = pa.schema([("key", pa.string()), ("value", pa.float64())])
        app = container.Appender.create(cpath, schema, app={"format": shard_mod.TABLE_FORMAT}, durable=False)
        for s in range(n_shards):
            tbl = pa.table(
                {
                    "key": [f"1:{s * rows_per_shard + i}" for i in range(rows_per_shard)],
                    "value": [float(i) * 0.1 for i in range(rows_per_shard)],
                },
                schema=schema,
            )
            app.commit(
                [
                    container.encode(
                        schema,
                        tbl.to_batches(),
                        dict(base_id=s * rows_per_shard, slot_count=rows_per_shard, n_records=rows_per_shard),
                    )
                ]
            )

        info, rows = container.read_index(cpath)

        # N+1 per-shard reads
        t0 = time.perf_counter()
        n1_tables = [container.read_table(cpath, info, [row]) for row in rows]
        n1_full = pa.concat_tables(n1_tables)
        n1_ms = (time.perf_counter() - t0) * 1000.0

        # Batched single container read (what qsar/results.py now does)
        t1 = time.perf_counter()
        batched = container.read_table(cpath, info, rows)
        batched_ms = (time.perf_counter() - t1) * 1000.0

        assert n1_full.num_rows == batched.num_rows == n_shards * rows_per_shard
        return {
            "shards": n_shards,
            "n_plus_1_ms": round(n1_ms, 2),
            "batched_ms": round(batched_ms, 2),
            "speedup_x": round(n1_ms / max(batched_ms, 1e-6), 2),
        }


def bench_incremental_commits(n_commits: int = 1000) -> dict[str, float]:
    with tempfile.TemporaryDirectory(prefix="bench_inc_") as td:
        cpath = Path(td) / "inc.arrows"
        schema = pa.schema([("id", pa.int64()), ("val", pa.float64())])
        tbl = pa.table({"id": [1, 2, 3, 4], "val": [0.1, 0.2, 0.3, 0.4]}, schema=schema)
        encoded = container.encode(schema, tbl.to_batches(), dict(base_id=0, slot_count=4, n_records=4))

        t0 = time.perf_counter()
        app = container.Appender.create(cpath, schema, app={"format": shard_mod.TABLE_FORMAT}, durable=False)
        for _ in range(n_commits):
            app.commit([encoded])
        write_s = time.perf_counter() - t0

        idx_kb = container.index_path(cpath).stat().st_size / 1024.0
        cold_t0 = time.perf_counter()
        _info, idx_tbl = container.read_index_table(cpath)
        cold_idx_ms = (time.perf_counter() - cold_t0) * 1000.0
        assert idx_tbl.num_rows == n_commits

        warm_times: list[float] = []
        for _ in range(100):
            w0 = time.perf_counter()
            container.read_index_table(cpath)
            warm_times.append((time.perf_counter() - w0) * 1000.0)

        return {
            "commits": n_commits,
            "append_total_s": round(write_s, 4),
            "index_kb": round(idx_kb, 1),
            "read_index_cold_ms": round(cold_idx_ms, 3),
            "read_index_cached_p50_ms": round(_pct(warm_times, 50), 4),
        }


def bench_delta_reads(n_rows: int = 200_000, batch: int = 10_000) -> dict[str, float]:
    """DeltaCollection reads (P1): ``n_rows`` docking-result-like rows upserted in ``batch``-row
    commits, 1 % of them updated again; full, key and filtered reads, cold and warm (ms)."""
    import numpy as np

    from ms_flow.core.data import overlays
    from ms_flow.strata import DeltaCollection

    schema = pa.schema([("id", pa.int64()), ("molecule_id", pa.int64()), ("run_id", pa.int64()),
                        ("score", pa.float64()), ("extra_json", pa.string())])
    out: dict[str, float] = {}
    with tempfile.TemporaryDirectory() as tmp:
        db = ProjectStore.open_at(Path(tmp) / "project.db", storage_mode="strata")
        dc = DeltaCollection(db, "bench_results", schema=schema, key=("id",), records_per_shard=4096)
        rng = np.random.default_rng(0)
        t0 = time.perf_counter()
        for start in range(0, n_rows, batch):
            ids = np.arange(start, min(n_rows, start + batch), dtype=np.int64)
            dc.upsert(pa.table({"id": ids, "molecule_id": ids // 4, "run_id": ids % 7, "score": rng.normal(-7, 1, len(ids)),
                                "extra_json": pa.array(['{"pose": 1}'] * len(ids))}, schema=schema))
        again = rng.choice(n_rows, n_rows // 100, replace=False).astype(np.int64)
        dc.upsert(pa.table({"id": again, "molecule_id": again // 4, "run_id": again % 7, "score": np.zeros(len(again)),
                            "extra_json": pa.array(["{}"] * len(again))}, schema=schema))
        out["write_s"] = time.perf_counter() - t0

        def ms(fn, repeat=5):
            best = float("inf")
            for _ in range(repeat):
                t = time.perf_counter()
                fn()
                best = min(best, time.perf_counter() - t)
            return best * 1000

        key = int(again[0])
        overlays._LIVE.clear()
        t = time.perf_counter()
        full = dc.read_latest()
        out["full_cold_ms"] = (time.perf_counter() - t) * 1000
        assert full.num_rows == n_rows
        out["full_warm_ms"] = ms(dc.read_latest)
        out["get_warm_ms"] = ms(lambda: dc.read_latest(filters={"id": key}))
        out["page_warm_ms"] = ms(lambda: dc.read_latest(filters={"run_id": 3, "molecule_id": list(range(0, n_rows // 4, 997))}))

        def cold_get():
            overlays._LIVE.clear()
            dc.read_latest(filters={"id": key})
        out["get_cold_ms"] = ms(cold_get)
        out["containers"] = len(dc._containers(catalog.active_version_id(db, "bench_results")))
        db.disconnect()
    return out


def main() -> None:
    report = {
        "payloads_large_400_pdbs": bench_payloads_large(),
        "payloads_small_100x10": bench_payloads_small(),
        "four_storage_modes_20k": bench_four_storage_modes(),
        "entity_id_vs_strata_id_16c": bench_entity_id_vs_strata_id(),
        "qsar_batched_vs_n_plus_1": bench_qsar_batched_vs_n_plus_1(),
        "incremental_1000_commits": bench_incremental_commits(),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    import sys

    if sys.argv[1:2] == ["delta"]:  # python bench_strata_v2.py delta [n_rows ...]
        for n in [int(a) for a in sys.argv[2:]] or [200_000]:
            print(n, json.dumps(bench_delta_reads(n), indent=2))
    else:
        main()
