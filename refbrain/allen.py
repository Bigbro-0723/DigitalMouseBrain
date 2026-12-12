"""Ingest helpers for Allen Mouse Brain Connectivity Atlas (projection data)."""
from __future__ import annotations

import json
import urllib.parse
import urllib.request
from pathlib import Path

BASE = "https://api.brain-map.org/api/v2"
UA = {"User-Agent": "refbrain/0.1 (offline-first reference brain)"}


def _get(url: str) -> dict:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=120) as fh:
        return json.loads(fh.read())


def unionizes_by_injection(structure_ids: list[int], num_rows: int = 10, retries: int = 3) -> list[dict]:
    """Injection rows (is_injection=true) for the given structures, one query each.

    A single query with ``structure_id$in<...>`` times out server-side (HTTP 504)
    for long id lists, so the list is queried one structure at a time.
    """
    rows: list[dict] = []
    for sid in structure_ids:
        url = (f"{BASE}/data/query.json?criteria=model::ProjectionStructureUnionize,"
               f"rma::criteria,[is_injection$eqtrue],[structure_id$eq{sid}]&num_rows={num_rows}")
        last = None
        for attempt in range(retries):
            try:
                payload = _get(url)
                if not isinstance(payload.get("msg"), list):
                    raise RuntimeError(f"Allen API error: {payload.get('msg')}")
                rows.extend(payload["msg"])
                break
            except Exception as exc:  # transient gateway timeouts are common
                last = exc
                time.sleep(2 * (attempt + 1))
        else:
            raise RuntimeError(f"injection query failed for structure {sid}: {last}")
    return rows


def unionizes_for_dataset(dataset_id: int, retries: int = 3) -> list[dict]:
    url = (f"{BASE}/data/query.json?criteria=model::ProjectionStructureUnionize,"
           f"rma::criteria,[section_data_set_id$eq{dataset_id}]&num_rows=5000")
    last = None
    for attempt in range(retries):
        try:
            payload = _get(url)
            if not isinstance(payload.get("msg"), list):
                raise RuntimeError(f"Allen API error: {payload.get('msg')}")
            return payload["msg"]
        except Exception as exc:
            last = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"unionize query failed for dataset {dataset_id}: {last}")


def cached(path: Path, key: str, producer):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    value = producer()
    path.write_text(json.dumps(value), encoding="utf-8")
    return value


def ingest(cache_dir: Path, ssp_structure_ids: list[int], max_datasets: int = 3) -> dict:
    """Return {dataset_id: {"injection": row, "unionizes": [...]}} for datasets injecting into SSp.

    Datasets are ranked by injection quality (max voxel density) and only whole
    experiments are fetched, because the unionize table is only meaningful per
    experiment.
    """
    cache_dir.mkdir(parents=True, exist_ok=True)
    injection_rows = cached(
        cache_dir / "allen_conn_injections.json", "injections",
        lambda: unionizes_by_injection(ssp_structure_ids, num_rows=10),
    )
    scored = sorted(injection_rows, key=lambda r: -float(r.get("max_voxel_density") or 0.0))
    results = {}
    for row in scored:
        ds = int(row["section_data_set_id"])
        if ds in results:
            continue
        if len(results) >= max_datasets:
            break
        rows = cached(cache_dir / f"allen_conn_{ds}.json", str(ds), lambda ds=ds: unionizes_for_dataset(ds))
        results[ds] = {"injection": row, "unionizes": rows}
    return results
import time
