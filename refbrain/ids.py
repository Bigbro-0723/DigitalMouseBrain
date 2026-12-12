"""Stable identifier scheme for the reference brain (v0.1).

Identifiers are deterministic functions of (entity kind, version namespace,
source-internal key).  Re-running the build therefore yields byte-identical
IDs, which is what makes downstream (v0.2) references durable.
"""
from __future__ import annotations

import hashlib
import json
from typing import Any

CCF_VERSION = "CCF2017"
NETWORK_ID = "BOAS2014-AMIRA"
CONNECTIVITY_VERSION = "CONN2011"


def _h(obj: Any) -> str:
    return hashlib.sha1(json.dumps(obj, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()[:12]


def structure_id(allen_id: int, version: str = CCF_VERSION) -> str:
    return f"RB:STR:{version}:{int(allen_id)}"


def network_id(name: str = NETWORK_ID) -> str:
    return f"RB:VNW:{name}"


def node_id(node_key: int | str, network: str = NETWORK_ID) -> str:
    return f"RB:VND:{network}:{node_key}"


def segment_id(seg_key: int | str, network: str = NETWORK_ID) -> str:
    return f"RB:VES:{network}:{seg_key}"


def evidence_id(kind: str, canonical: dict) -> str:
    return f"RB:EVD:{kind}:{_h(canonical)}"


def projection_id(dataset_id: int, target_allen_id: int) -> str:
    return f"RB:PRJ:{CONNECTIVITY_VERSION}:{dataset_id}:{target_allen_id}"
