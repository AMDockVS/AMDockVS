"""Names and literals, and nothing else at import: every worker loads this module.

What needs the settings or the project API is built when first asked for (see `__getattr__`).
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

AMDOCKVS_APP_ID = "amdockvs"
AMDOCKVS_SCOPE_ID = "docking"
AMDOCKVS_APP_NAME = "AMDockVS"
RESOURCE_IMPORT_STATS = "import_stats"
RESOURCE_DOCKING_RESULTS = "docking_results"
RESOURCE_QSAR_MODELS = "qsar_models"
RESOURCE_POCKET_PREDICTIONS = "pocket_predictions"
RESOURCE_SHARDS = "shards"
# Shortest docking-box edge (Å) anywhere: below it a drug-sized ligand cannot turn in the box.
MIN_BOX_EDGE = 8.0

TABLE_CODES = "amd_codes"
TABLE_COLLECTIONS = "ms_collections"
TABLE_MOLECULES = "amd_molecules"
TABLE_IMPORT_BATCHES = "amd_import_batches"
TABLE_PAYLOADS = "ms_payloads"  # ms_flow's; app columns `<role>_payload_id` reference it
# Payload series: payloads with the same lifetime share volumes/containers (ms_flow.payloads).
SERIES_MOLECULES = "molecules"  # ligand structures, stored + current, and their models
SERIES_RECEPTORS = "receptors"  # receptor structures, stored + current, and their models
SERIES_PREPARED = "prepared"  # engine inputs (PDBQT), re-made when the structure changes
SERIES_POSES = "poses"  # docking poses (SDF)
SERIES_REFERENCES = "references"  # frozen complex references, never rewritten
SERIES_AUX = "aux"  # sidecars (ESMFold PAE)
SERIES_PROPERTIES = "properties"  # imported SDF tags, one Arrow stream per import batch
TABLE_MOLECULE_REPRESENTATIONS = "amd_molecule_representations"
TABLE_MOLECULE_MODELS = "amd_molecule_models"
TABLE_BINDING_SITES = "amd_binding_sites"
TABLE_RECEPTOR_PREPS = "amd_receptor_preps"
TABLE_LIGAND_PREPS = "amd_ligand_preps"
TABLE_DOCKING_RUNS = "amd_docking_runs"
TABLE_DOCKING_RESULTS = "amd_docking_results"
TABLE_INTERACTION_RESULTS = "amd_interaction_results"
TABLE_DESCRIPTOR_BLOCKS = "amd_descriptor_blocks"
TABLE_FINGERPRINTS = "amd_fingerprint_records"
TABLE_MOLECULE_SETS = "amd_molecule_sets"
TABLE_MOLECULE_SET_MEMBERS = "amd_molecule_set_members"
TABLE_LIGAND_ACTIVITIES = "amd_ligand_activities"
TABLE_COMPLEXES = "amd_complexes"
TABLE_QSAR_MODELS = "amd_qsar_models"
TABLE_QSAR_MODEL_MEMBERS = "amd_qsar_model_members"
TABLE_QSAR_PREDICTIONS = "amd_qsar_predictions"
TABLE_CLUSTERING_RUNS = "amd_clustering_runs"
TABLE_CLUSTERING_RESULTS = "amd_clustering_results"
TABLE_SCREENING_TARGETS = "amd_screening_targets"

# Deprecated aliases kept temporarily while non-model consumers are migrated.
TABLE_REPRESENTATIONS = TABLE_MOLECULE_REPRESENTATIONS
TABLE_SETS = TABLE_MOLECULE_SETS
TABLE_SET_ITEMS = TABLE_MOLECULE_SET_MEMBERS
TABLE_RESULTS = TABLE_DOCKING_RESULTS
TABLE_ACTIVITIES = TABLE_LIGAND_ACTIVITIES


STATUS_FLAG_PAINS = 1 << 0
STATUS_FLAG_RO5_VIOLATION = 1 << 1


# MolSuite exposes a single logical CPU executor named "compute" (loky locally,
# ray when a cluster is configured). AMDockVS no longer picks a local backend
# variant — the backend is switched at the MolSuite layer, not per job.
DEFAULT_LOCAL_CPU_EXECUTOR = "compute"


def vina_recipe(runtime=None):
    """The official Vina binary, installed from Settings > External tools (see tools/vina.toml).
    One beside this interpreter (a conda `vina`) counts as installed too."""
    from amdockvs.core.paths import tools_home
    from amdockvs.integrations.envs import tool_spec

    beside = shutil.which("vina", path=str(Path(sys.executable).expanduser().resolve().parent))
    return tool_spec("vina").recipe(str(tools_home(runtime)), extra_paths=[beside] if beside else [])


def vina_command(runtime=None) -> str:
    """The vina executable: the configured path, else a sibling of this interpreter, else the
    managed install, else PATH.

    Resolved on demand rather than frozen at import, so pointing Settings at another build
    takes effect without restarting.
    """
    from amdockvs.core.configuration import app_config

    configured = str(app_config(runtime).docking.vina.path or "").strip()
    if configured:
        return str(Path(configured).expanduser())
    # which() adds .exe on Windows, so `vina.exe` beside the interpreter counts too.
    managed = Path(vina_recipe(runtime).candidates[-1])
    return shutil.which("vina", path=str(Path(sys.executable).expanduser().resolve().parent)) \
        or shutil.which(managed.name, path=str(managed.parent)) or shutil.which("vina") or "vina"


def __getattr__(name: str):
    """`DEFAULT_VINA_COMMAND`: the default for signatures, read from the
    settings by whoever asks for them, which a module that only runs a task does not."""
    if name == "DEFAULT_VINA_COMMAND":
        value = vina_command()
    else:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    globals()[name] = value
    return value


AMDOCKVS_LOCAL_EXECUTORS = ("thread", "compute")
AMDOCKVS_PROCESS_EXECUTORS = ("compute",)

# Jobs whose worker only touches its payload and the paths staged with it — no project.db,
# no GUI state — can run off this machine. "hpc" is a *backend*, not a name: the executor is
# registered under whatever the user called the worker, and MF matches the backend when the
# name is not in this tuple. An HPC chunk costs no local CPU token
# (`hpc_adapter.consumes_local_cpu_tokens is False`), so a cluster run and a local run
# proceed at the same time instead of taking turns.
AMDOCKVS_OFFLOADABLE_EXECUTORS = ("thread", "compute", "hpc")

# Shard jobs run beside the table's at a lower priority: the table's take the workers they
# can use, the shards the rest, instead of waiting idle CPUs out or halving the table's.
SHARDS_PRIORITY = -1


class ShardKind:
    """What the records of a shard file hold; ms_flow stores the int in the header, opaque."""

    BYTES = 0
    PDBQT = 1
    SDF = 2
    SMILES = 3
