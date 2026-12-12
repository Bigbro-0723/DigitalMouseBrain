"""Evidence records.

Every stored fact carries a provenance record.  ``status`` is one of:

observed  - measured in the cited source (or a direct transcription of it)
derived   - computed by this project from observed data (formula recorded)
inferred  - not directly measured; follows from a documented argument
assumed   - a modelling choice / placeholder; not evidence
simulated - produced by a model (unused in v0.1)

A missing value is never encoded as zero: absence is represented by the
``not_covered`` coverage status on the entity that lacks it.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict, field
from datetime import datetime, timezone
from typing import Iterable

from . import ids

STATUSES = ("observed", "derived", "inferred", "assumed", "simulated")


@dataclass
class Evidence:
    id: str
    entity_id: str
    entity_kind: str
    source_name: str
    source_version: str
    source_url: str
    license: str
    species: str
    status: str
    units: str = ""
    spatial_scale: str = ""
    method: str = ""
    specimen: str = ""
    upstream: str = ""          # comma separated upstream evidence ids
    note: str = ""
    retrieved_at: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds"))

    def __post_init__(self):
        if self.status not in STATUSES:
            raise ValueError(f"invalid evidence status: {self.status}")

    def as_row(self) -> dict:
        return asdict(self)

    @staticmethod
    def make(entity_id: str, entity_kind: str, source_name: str, source_version: str,
             source_url: str, license: str, species: str, status: str,
             upstream: Iterable[str] = (), **kw) -> "Evidence":
        canon = {
            "entity": entity_id, "kind": entity_kind, "src": source_name,
            "ver": source_version, "status": status,
        }
        return Evidence(
            id=ids.evidence_id(entity_kind, canon), entity_id=entity_id,
            entity_kind=entity_kind, source_name=source_name,
            source_version=source_version, source_url=source_url,
            license=license, species=species, status=status,
            upstream=",".join(upstream), **kw,
        )
