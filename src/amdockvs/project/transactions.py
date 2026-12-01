"""One catalog transaction for a multi-collection operation.

``ProjectStore.publish()`` is reentrant: every store call inside ``atomic`` joins one SQLite
transaction, so a failure halfway leaves every collection as it was. Work that must not run
before the commit (releasing payloads, deleting files) goes through ``after_commit``.
"""
from __future__ import annotations

from functools import wraps
from typing import Callable

from ms_flow.core.database import resolve_project_store


def atomic(project_db):
    """Context manager: one catalog transaction; nested calls join the outer one."""
    return resolve_project_store(project_db).publish()


def after_commit(project_db, job: Callable[[], None]) -> None:
    """Run ``job`` after the current transaction commits (now, outside one; never on rollback)."""
    resolve_project_store(project_db).after_commit(job)


def transactional(fn):
    """Run ``fn(project_db, ...)`` inside ``atomic(project_db)``."""
    @wraps(fn)
    def wrapper(project_db, *args, **kwargs):
        with atomic(project_db):
            return fn(project_db, *args, **kwargs)

    return wrapper


__all__ = ["after_commit", "atomic", "transactional"]
