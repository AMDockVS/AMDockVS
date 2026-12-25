"""Stored bytes for tests that need a prepared input, a pose or a reference without the importer."""
from amdockvs.core.constants import SERIES_MOLECULES
from amdockvs.project.strata_store import BlobStore


def seed_payload(store, data: bytes | str, kind: str = "sdf", series: str = SERIES_MOLECULES) -> int:
    """Store `data` in the project of `store` (a ProjectStore) and return its blob id."""
    data = data.encode() if isinstance(data, str) else bytes(data)
    (blob_id,) = BlobStore(store).put([(data, kind.lstrip(".").lower(), series)])
    return blob_id
