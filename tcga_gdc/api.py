from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence

import pandas as pd
import requests

from .utils import chunked


class GDCClient:
    """Thin wrapper around the GDC REST API: queries, clinical fetch, manifests."""

    def __init__(self, request_timeout: int = 300, log_fn: Callable[[str], None] = print) -> None:
        self.api_base = "https://api.gdc.cancer.gov"
        self.files_endpoint = f"{self.api_base}/files"
        self.cases_endpoint = f"{self.api_base}/cases"
        self.manifest_endpoint = f"{self.api_base}/manifest"
        self.request_timeout = request_timeout
        self._log = log_fn
        self.session = requests.Session()

    def log(self, msg: str) -> None:
        self._log(msg)

    def check_status(self) -> None:
        r = self.session.get(f"{self.api_base}/status", timeout=60)
        r.raise_for_status()
        self.log(f"GDC status OK: {r.json().get('status', 'unknown')}")

    def post_json(self, endpoint: str, payload: Dict) -> Dict:
        r = self.session.post(endpoint, json=payload, timeout=self.request_timeout)
        r.raise_for_status()
        return r.json()

    def query_modality(self, filters: Dict, page_size: int = 2000) -> List[Dict]:
        fields = ",".join([
            "file_id", "file_name", "file_size", "md5sum", "access",
            "data_category", "data_type", "experimental_strategy",
            "analysis.workflow_type",
            "cases.submitter_id",
            "cases.samples.submitter_id",
            "cases.samples.sample_type",
        ])

        all_hits: List[Dict] = []
        offset = 0
        total = None

        while True:
            payload = {
                "filters": filters,
                "fields": fields,
                "format": "JSON",
                "size": str(page_size),
                "from": str(offset),
            }
            data = self.post_json(self.files_endpoint, payload)
            hits = data.get("data", {}).get("hits", [])
            pagination = data.get("data", {}).get("pagination", {})
            total = pagination.get("total", total)

            all_hits.extend(hits)
            offset += len(hits)

            if not hits or (total is not None and offset >= int(total)):
                break

        return all_hits

    def fetch_case_metadata(
        self,
        project: str,
        case_ids: Sequence[str],
        chunk_size: int = 150,
    ) -> List[Dict]:
        expand = ",".join([
            "project", "samples", "diagnoses", "diagnoses.treatments",
            "demographic", "exposures", "follow_ups", "family_histories",
        ])

        all_hits: List[Dict] = []
        for batch_no, batch in enumerate(chunked(sorted(set(case_ids)), chunk_size), start=1):
            self.log(f"Fetching clinical metadata batch {batch_no}: {len(batch)} cases")
            payload = {
                "filters": {
                    "op": "and",
                    "content": [
                        {"op": "in", "content": {"field": "project.project_id", "value": [project]}},
                        {"op": "in", "content": {"field": "submitter_id", "value": batch}},
                    ],
                },
                "expand": expand,
                "format": "JSON",
                "size": str(max(200, len(batch) + 20)),
            }
            data = self.post_json(self.cases_endpoint, payload)
            all_hits.extend(data.get("data", {}).get("hits", []))

        dedup: Dict[str, Dict] = {}
        for hit in all_hits:
            sid = hit.get("submitter_id")
            if sid and sid not in dedup:
                dedup[sid] = hit

        return [dedup[k] for k in sorted(dedup)]

    def save_manifest(self, file_ids: Sequence[str], out_path: Path) -> Path:
        file_ids = list(pd.Series(file_ids).dropna().astype(str).unique())
        payload = {"ids": file_ids}
        last_exc: Exception = RuntimeError("no attempts made")
        for attempt in range(4):
            try:
                r = self.session.post(
                    self.manifest_endpoint,
                    headers={"Content-Type": "application/json"},
                    data=json.dumps(payload),
                    timeout=self.request_timeout,
                )
                r.raise_for_status()
                out_path.write_bytes(r.content)
                self.log(f"Wrote manifest: {out_path} ({len(file_ids)} file IDs)")
                return out_path
            except requests.exceptions.ConnectionError as exc:
                last_exc = exc
                wait = 2 ** attempt
                self.log(
                    f"  manifest POST connection error (attempt {attempt+1}/4),"
                    f" retrying in {wait}s: {exc}"
                )
                time.sleep(wait)
                self.session.close()
                self.session = requests.Session()
        raise last_exc
