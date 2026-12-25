"""Run by the isolated nvMolKit interpreter. Input and output are Arrow IPC streams."""
import csv
from functools import cache
from pathlib import Path
import sys


@cache
def _queries():
    from rdkit import Chem, RDConfig
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

    params = Chem.SmartsParserParams()
    params.mergeHs = True
    with (Path(RDConfig.RDDataDir) / "Pains" / "wehi_pains.csv").open() as file:
        patterns = {label[7:-1]: Chem.MolFromSmarts(smarts, params) for smarts, label in csv.reader(file)}
    catalog = FilterCatalog(FilterCatalogParams(FilterCatalogParams.FilterCatalogs.PAINS))
    names = [catalog.GetEntryWithIdx(i).GetDescription() for i in range(catalog.GetNumEntries())]
    if len(patterns) != 480 or set(patterns) != set(names) or any(mol is None for mol in patterns.values()):
        raise RuntimeError("The PAINS SMARTS do not match the RDKit catalogue.")
    return names, [patterns[name] for name in names]


def main():
    import numpy as np
    import pyarrow as pa
    import torch
    from rdkit import Chem, rdBase
    from nvmolkit.substructure import SubstructSearchConfig, hasSubstructMatch

    if rdBase.rdkitVersion != "2026.03.1" or not torch.cuda.is_available() or torch.cuda.get_device_capability(0)[0] < 7:
        return 2
    config = SubstructSearchConfig(gpuIds=[0], algorithm="dfs", preprocessingThreads=2)
    if "--probe" in sys.argv:
        result = hasSubstructMatch([Chem.MolFromSmiles("CCO")], [Chem.MolFromSmarts("[#8]")], config)
        return 0 if result[0, 0] else 2

    names, patterns = _queries()
    schema = pa.schema([("alerts", pa.list_(pa.string()))])
    with pa.ipc.open_stream(sys.stdin.buffer) as source, pa.ipc.new_stream(sys.stdout.buffer, schema) as sink:
        for batch in source:
            molecules = [Chem.Mol(raw) for raw in batch[0].to_pylist()]
            result = hasSubstructMatch(molecules, patterns, config)
            alerts = [sorted({names[i] for i in np.flatnonzero(row)}) for row in result]
            sink.write_batch(pa.record_batch([pa.array(alerts, type=schema[0].type)], schema=schema))
    return 0


if __name__ == "__main__":
    sys.exit(main())
