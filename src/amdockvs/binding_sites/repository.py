"""Reads of `BindingSite` rows that other features need.

Docking asks "which box does this receptor dock into?" on every run and every
readiness check; that lookup lives here so `binding_sites` stays the only
package that knows the store.
"""
from __future__ import annotations

from typing import Any

from ms_flow.table import Expr, coalesce, col, concat, if_else, lookup

from amdockvs.core.constants import TABLE_BINDING_SITES
from amdockvs.models import BindingSite
from amdockvs.project.strata_store import BindingSiteStore


def _resolve_db(db_or_session):
    if hasattr(db_or_session, "db_path") or hasattr(db_or_session, "engine"):
        return db_or_session
    bind = getattr(db_or_session, "get_bind", None)
    if callable(bind):
        engine = bind()
        db_path = getattr(getattr(engine, "url", None), "database", None)
        if db_path:
            from ms_flow.core.database.project import ProjectStore

            return ProjectStore.open_cached(db_path)
    return db_or_session


def active_sites(project_db, molecule_id: int) -> list[BindingSite]:
    """Every site of the molecule flagged `is_active`, oldest first: the sites it docks into.

    A receptor with three of them is docked three times, once per site."""
    return BindingSiteStore(_resolve_db(project_db)).list_records(
        molecule_id=int(molecule_id),
        is_active=True,
    )


def active_site(project_db, receptor) -> BindingSite | None:
    """The receptor's first active site: what a single-box view (the 3D box, a readiness check)
    shows. Docking reads `active_sites` instead — there may be several."""
    sites = active_sites(project_db, int(receptor.id or 0))
    return sites[0] if sites else None


def set_active(project_db, molecule_id: int, site_id: int | None) -> None:
    """Make `site_id` the molecule's only active site (None: none active)."""
    BindingSiteStore(_resolve_db(project_db)).set_active(
        int(molecule_id),
        None if site_id is None else int(site_id),
    )


def set_site_active(project_db, site_id: int, active: bool) -> None:
    """Turn one site on or off, leaving the molecule's other sites alone: a checkbox, not a
    radio button."""
    BindingSiteStore(_resolve_db(project_db)).set_site_active(int(site_id), bool(active))


def site_payload(site: BindingSite | None) -> dict[str, Any] | None:
    """The box as a plain mapping for job params and table rows."""
    if site is None or not bool(site.is_defined):
        return None
    return {
        "binding_site_id": int(site.id or 0) or None,
        "center": [float(site.center_x or 0.0), float(site.center_y or 0.0), float(site.center_z or 0.0)],
        "size": [float(site.size_x or 0.0), float(site.size_y or 0.0), float(site.size_z or 0.0)],
        "spacing": float(dict(site.extra_data or {}).get("spacing") or 0.375),
    }


def site_name_expr(model=None) -> Expr:
    """The name of the site a row points at (``binding_site_id``), ``BS <id>`` for an unnamed one."""
    site = col("binding_site_id")
    name = lookup(site, TABLE_BINDING_SITES, "id", "name")
    return if_else(lookup(site, TABLE_BINDING_SITES, "id", "id").is_valid(),
                   coalesce(if_else(name != "", name), concat("BS ", site)))


__all__ = ["active_site", "active_sites", "set_active", "set_site_active", "site_name_expr",
           "site_payload"]
