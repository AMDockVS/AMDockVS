"""Native QSAR files registered in the project's artifact catalog."""

from pathlib import Path
from uuid import uuid4

from ms_flow.artifacts import ArtifactRegistry
from ms_flow.strata import resolve_path, store_path

from amdockvs.models import QSARModelRecord


def register_model(project, record: QSARModelRecord, artifact: bytes | Path) -> QSARModelRecord:
    registry = ArtifactRegistry(project)
    with project.publish():
        if isinstance(artifact, bytes):
            filename = registry.write_file(f"models/{uuid4().hex}/model.joblib", artifact)
        else:
            filename = store_path(project, artifact)
        record.model_path = filename
        saved = project.insert(record)
        entry = Path(filename)
        registry.register(
            entity_kind="qsar_model", entity_id=saved.id, artifact_kind="model",
            path=str(entry.parent), format="joblib",
            metadata={"entrypoint": entry.name, "framework": saved.engine,
                      "owned": isinstance(artifact, bytes)},
        )
    return saved


def model_entrypoint(project, record: QSARModelRecord) -> Path:
    import json

    artifact = ArtifactRegistry(project).current(entity_kind="qsar_model", entity_id=record.id,
                                                artifact_kind="model")
    if artifact is None:  # models created before references were catalogued
        return Path(resolve_path(project, record.model_path))
    directory = Path(resolve_path(project, artifact.path))
    return directory / json.loads(artifact.metadata_json)["entrypoint"]
