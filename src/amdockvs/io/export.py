"""Export stored structures: poses as one SDF with their scores, any structure as a file (or a ZIP).

Pure functions over a `PayloadStore` (`core.payloads.payload_store(project)`): nothing here knows
about Qt, so the UI calls them from `run_async` and a script can call them as they are.
"""
from __future__ import annotations

import re
import zipfile
from pathlib import Path
from typing import Any, Iterable, Sequence

# What a pose row carries into the SDF: property name -> DockingHitSummary attribute.
POSE_PROPERTIES = {
    "Ligand": "ligand_name",
    "Receptor": "receptor_name",
    "Engine": "engine",
    "Protocol": "protocol_label",
    "Score": "score",
    "RMSD_vs_reference": "rmsd_vs_reference",
    "Ligand_efficiency": "ligand_efficiency",
    "Predicted_pKi": "predicted_pki",
    "Fit_quality": "fit_quality",
}


def _record(text: str, title: str, properties: dict[str, Any]) -> str:
    """One SDF record with a title (kept when it has one) and the properties after its last item."""
    lines = text.rstrip().split("\n")
    if lines and lines[-1].strip() == "$$$$":
        lines.pop()
    if lines and not lines[0].strip():
        lines[0] = title
    items = "".join(f"> <{name}>\n{value}\n\n" for name, value in properties.items())
    return "\n".join(lines) + "\n" + items + "$$$$\n"


def export_poses_sdf(store, hits: Iterable[Any], dest: str | Path) -> int:
    """Write the pose of every hit (a `DockingHitSummary`) to the SDF `dest`, with `POSE_PROPERTIES`
    as data items; a pose in a format other than SDF is skipped. Returns the number written."""
    hits = [hit for hit in hits if getattr(hit, "pose_payload_id", None)]
    by_id = {int(hit.pose_payload_id): hit for hit in hits}
    kinds = store.kinds(by_id)
    count = 0
    with open(dest, "w", encoding="utf-8", newline="\n") as out:
        for payload_id, data in store.iter_bytes(i for i in by_id if kinds.get(i) == "sdf"):
            hit = by_id[payload_id]
            properties = {name: getattr(hit, attr) for name, attr in POSE_PROPERTIES.items()
                          if getattr(hit, attr, None) not in (None, "")}
            out.write(_record(data.decode(), str(hit.ligand_name), properties))
            count += 1
    return count


def _safe(name: str) -> str:
    return re.sub(r"[^\w.+-]+", "_", name).strip("._") or "structure"


def export_structures(store, items: Sequence[tuple[str, int | tuple[bytes, str]]], dest: str | Path) -> int:
    """Export catalog payloads and library records as individual files or as a ZIP."""
    names = {int(source): name for name, source in items if source and not isinstance(source, tuple)}
    kinds = store.kinds(names)
    taken: set[str] = set()

    def filename(name, kind, identity):
        stem = _safe(name)
        file = f"{stem}.{kind}"
        if file in taken:
            file = f"{stem}_{identity}.{kind}"
        taken.add(file)
        return file

    wanted = [i for i in names if i in kinds]

    def files():
        for payload_id, data in store.iter_bytes(wanted):
            yield filename(names[payload_id], kinds[payload_id], payload_id), data
        for index, (name, source) in enumerate(items, 1):
            if isinstance(source, tuple):
                data, kind = source
                yield filename(name, kind, f"library_{index}"), data

    count = 0
    dest = Path(dest)
    if dest.suffix.lower() == ".zip":
        with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as archive:
            for name, data in files():
                archive.writestr(name, data)
                count += 1
    else:
        dest.mkdir(parents=True, exist_ok=True)
        for name, data in files():
            (dest / name).write_bytes(data)
            count += 1
    return count


__all__ = ["POSE_PROPERTIES", "export_poses_sdf", "export_structures"]
