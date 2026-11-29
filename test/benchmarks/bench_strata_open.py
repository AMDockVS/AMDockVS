"""Compare opening the browser against the previous eager shard snapshot."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import sqlite3
from statistics import median
import subprocess
import sys
from time import perf_counter
from types import ModuleType
from tempfile import TemporaryDirectory

from ms_flow.core.database import ProjectStore

from amdockvs.molecules.shard_browser import ShardMoleculeIndex


def baseline(ref):
    filename = "src/amdockvs/molecules/shard_browser.py"
    code = subprocess.check_output(["git", "show", f"{ref}:{filename}"], text=True)
    module = ModuleType("_previous_shard_browser")
    sys.modules[module.__name__] = module
    exec(compile(code, filename, "exec"), module.__dict__)
    return module.ShardMoleculeIndex


def measure(cls, db, offset):
    then = perf_counter()
    index = cls(db)
    opened = (perf_counter() - then) * 1000
    then = perf_counter()
    rows = index.page(offset, 200)
    first = (perf_counter() - then) * 1000
    samples = []
    for _ in range(30):
        then = perf_counter()
        assert len(index.page(offset, 200)) == 200
        samples.append((perf_counter() - then) * 1000)
    return dict(rows=index.total, open_ms=round(opened, 3), first_page_ms=round(first, 3),
                warm_page_ms=round(median(samples), 3)), [(row.id, row.structure) for row in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("db", type=Path)
    parser.add_argument("--baseline", default="feat/strata-ranges")
    args = parser.parse_args()
    modes = [("eager", baseline(args.baseline)), ("lazy", ShardMoleculeIndex)]
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        copy = root / "project.db"
        with sqlite3.connect(args.db.resolve().as_uri() + "?mode=ro", uri=True) as source, sqlite3.connect(copy) as target:
            source.backup(target)
        if (cuts := args.db.parent / "exclusions").is_dir():
            shutil.copytree(cuts, root / "exclusions")
        db = ProjectStore.open_at(copy)
        try:
            for rep in range(9):
                offset = 100_000 + 400_000 * rep
                expected = None
                for mode, cls in modes[::(-1 if rep % 2 else 1)]:
                    result, contents = measure(cls, db, offset)
                    if expected is None:
                        expected = contents
                    assert contents == expected and len(contents) == 200
                    print(json.dumps(dict(rep=rep, mode=mode, **result)), flush=True)
        finally:
            db.disconnect()


if __name__ == "__main__":
    main()
