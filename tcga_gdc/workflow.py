from __future__ import annotations

import json
import shutil
import subprocess
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pandas as pd

from .api import GDCClient
from .clinical import ClinicalBuilder
from .converters import Converters, prefix_columns
from .filters import DEFAULT_MODALITIES, AVAILABLE_MODALITIES, modality_filters
from .utils import tcga_case_id, tcga_sample_id, tcga_sample_type_code


class GDCWorkflow:
    """Orchestrates the full GDC download-and-convert pipeline for any TCGA project."""

    def __init__(
        self,
        outdir: Path,
        project: str = "TCGA-BRCA",
        modalities: Optional[List[str]] = None,
        request_timeout: int = 300,
        gdc_client: Optional[str] = None,
        n_processes: int = 8,
        retry_amount: int = 8,
        wait_time: int = 8,
        max_rounds: int = 4,
        primary_tumor_only: bool = True,
    ) -> None:
        self.project = project
        self.modalities = modalities or list(DEFAULT_MODALITIES)
        self.outdir = outdir
        self.gdc_client = gdc_client or shutil.which("gdc-client") or "gdc-client"
        self.n_processes = n_processes
        self.retry_amount = retry_amount
        self.wait_time = wait_time
        self.max_rounds = max_rounds
        self.primary_tumor_only = primary_tumor_only

        unknown = [m for m in self.modalities if m not in AVAILABLE_MODALITIES]
        if unknown:
            raise ValueError(f"Unknown modalities: {unknown}. Available: {AVAILABLE_MODALITIES}")

        self.metadata_dir = outdir / "metadata"
        self.manifest_dir = outdir / "manifests"
        self.download_dir = outdir / "downloads" / "combined"
        self.tables_dir = outdir / "tables"
        self.clinical_dir = outdir / "metadata" / "clinical"

        for d in [outdir, self.metadata_dir, self.manifest_dir,
                  self.download_dir, self.tables_dir, self.clinical_dir]:
            d.mkdir(parents=True, exist_ok=True)

        self.client = GDCClient(request_timeout=request_timeout, log_fn=self.log)
        self.clinical = ClinicalBuilder(
            clinical_dir=self.clinical_dir,
            tables_dir=self.tables_dir,
            metadata_dir=self.metadata_dir,
            log_fn=self.log,
        )
        self.converters = Converters(
            download_dir=self.download_dir,
            tables_dir=self.tables_dir,
            log_fn=self.log,
        )

    def log(self, msg: str) -> None:
        print(msg, flush=True)

    # ------------------------------------------------------------------
    # Metadata query & matching
    # ------------------------------------------------------------------

    def _normalize_hits_to_sample_table(self, hits: Sequence[Dict]) -> pd.DataFrame:
        rows: List[Dict] = []
        for h in hits:
            analysis = h.get("analysis") or {}
            for case in h.get("cases", []) or []:
                case_submitter = case.get("submitter_id")
                for sample in case.get("samples", []) or []:
                    sid_full = sample.get("submitter_id")
                    rows.append({
                        "file_id": h.get("id") or h.get("file_id"),
                        "file_name": h.get("file_name"),
                        "file_size": h.get("file_size"),
                        "md5sum": h.get("md5sum"),
                        "access": h.get("access"),
                        "data_category": h.get("data_category"),
                        "data_type": h.get("data_type"),
                        "experimental_strategy": h.get("experimental_strategy"),
                        "workflow_type": analysis.get("workflow_type"),
                        "case_submitter_id": case_submitter,
                        "sample_submitter_id": sid_full,
                        "sample_id": tcga_sample_id(sid_full),
                        "sample_type": sample.get("sample_type"),
                        "sample_type_code": tcga_sample_type_code(sid_full),
                    })

        df = pd.DataFrame(rows)
        if df.empty:
            return df

        if self.primary_tumor_only:
            df = df[df["sample_type_code"] == "01"].copy()

        df = df.dropna(subset=["sample_id", "file_id"]).copy()

        duplicate_report = (
            df.groupby("sample_id", as_index=False)
            .size()
            .query("size > 1")
            .sort_values(["size", "sample_id"], ascending=[False, True])
        )
        if not duplicate_report.empty:
            duplicate_report.to_csv(
                self.metadata_dir / "duplicate_files_per_sample_report.tsv",
                sep="\t", index=False,
            )

        return (
            df.sort_values(["sample_id", "file_id"])
            .drop_duplicates(subset=["sample_id"], keep="first")
            .reset_index(drop=True)
        )

    def build_matched_metadata(self) -> Tuple[Dict[str, pd.DataFrame], List[str]]:
        """Query GDC for all requested modalities and return matched samples."""
        filters = modality_filters(self.project)
        self.log("Querying GDC file metadata...")

        modality_dfs: Dict[str, pd.DataFrame] = {}
        for mod in self.modalities:
            hits = self.client.query_modality(filters[mod])
            self.log(f"{mod.upper()} hits: {len(hits)}")
            modality_dfs[mod] = self._normalize_hits_to_sample_table(hits)
            self.log(f"{mod.upper()} unique samples: {len(modality_dfs[mod])}")

        # Intersect all modalities
        sample_sets = {mod: set(df["sample_id"]) for mod, df in modality_dfs.items()}
        common_samples = sorted(set.intersection(*sample_sets.values()))
        label = " ∩ ".join(m.upper() for m in self.modalities)
        self.log(f"{label} matched sample count: {len(common_samples)}")

        # Filter each modality to matched samples and save
        matched: Dict[str, pd.DataFrame] = {}
        for mod, df in modality_dfs.items():
            matched[mod] = df[df["sample_id"].isin(common_samples)].copy().sort_values("sample_id")
            matched[mod].to_csv(
                self.metadata_dir / f"{mod}_matched_file_metadata.tsv", sep="\t", index=False
            )

        pd.DataFrame({"sample_id": common_samples}).to_csv(
            self.metadata_dir / "matched_samples.tsv", sep="\t", index=False
        )

        # Sample overlap summary: individual counts + all pairwise + full intersection
        overlap_rows = [{"comparison": mod.upper(), "n_samples": len(s)} for mod, s in sample_sets.items()]
        for r in range(2, len(self.modalities) + 1):
            for combo in combinations(self.modalities, r):
                label_combo = "_intersect_".join(m.upper() for m in combo)
                n = len(set.intersection(*[sample_sets[m] for m in combo]))
                overlap_rows.append({"comparison": label_combo, "n_samples": n})
        pd.DataFrame(overlap_rows).to_csv(
            self.metadata_dir / "sample_overlap_summary.tsv", sep="\t", index=False
        )

        return matched, common_samples

    # ------------------------------------------------------------------
    # Manifests
    # ------------------------------------------------------------------

    def create_manifests(self, matched: Dict[str, pd.DataFrame]) -> Path:
        for mod, df in matched.items():
            self.client.save_manifest(df["file_id"], self.manifest_dir / f"{mod}_manifest.txt")

        combined = [fid for df in matched.values() for fid in df["file_id"]]
        return self.client.save_manifest(combined, self.manifest_dir / "combined_manifest.txt")

    # ------------------------------------------------------------------
    # Download
    # ------------------------------------------------------------------

    def run_gdc_client_with_resume(self, manifest_path: Path) -> Dict:
        if not shutil.which(self.gdc_client) and self.gdc_client == "gdc-client":
            raise FileNotFoundError(
                "gdc-client was not found in PATH. Install it or pass --gdc-client /path/to/gdc-client."
            )

        self.download_dir.mkdir(parents=True, exist_ok=True)
        log_dir = self.download_dir / "_logs"
        log_dir.mkdir(exist_ok=True)

        last_result: Optional[subprocess.CompletedProcess] = None

        for round_no in range(1, self.max_rounds + 1):
            cmd = [
                self.gdc_client, "download",
                "-m", str(manifest_path),
                "-d", str(self.download_dir),
                "-n", str(self.n_processes),
                "--retry-amount", str(self.retry_amount),
                "--wait-time", str(self.wait_time),
                "--log-file", str(log_dir / f"gdc_client_round_{round_no}.log"),
            ]
            self.log(f"\n[Round {round_no}/{self.max_rounds}] Running: {' '.join(cmd)}")
            result = subprocess.run(cmd, text=True, capture_output=True)
            last_result = result

            if result.stdout:
                self.log(result.stdout[-4000:])
            if result.stderr:
                self.log(result.stderr[-4000:])

            partials = list(self.download_dir.rglob("*.partial"))
            self.log(f"Return code: {result.returncode}")
            self.log(f"Partial files remaining: {len(partials)}")

            if result.returncode == 0:
                self.log("Download completed successfully.")
                break

            # Do NOT stop early on "no .partial files": gdc-client can fail with a
            # tarfile error (incomplete tarball from a dropped connection) and leave
            # no .partial markers even though many files are still missing.
            # gdc-client's own resume logic skips already-extracted files, so
            # re-running is always safe.
            if round_no < self.max_rounds:
                self.log(f"Exit code {result.returncode}. Retrying (round {round_no+1}/{self.max_rounds})...")
                time.sleep(3)
            else:
                self.log(f"Exit code {result.returncode}. Max rounds reached.")

        summary = {
            "returncode": last_result.returncode if last_result else None,
            "stdout_tail": (last_result.stdout or "")[-4000:] if last_result else "",
            "stderr_tail": (last_result.stderr or "")[-4000:] if last_result else "",
            "partials_remaining": len(list(self.download_dir.rglob("*.partial"))),
            "download_dir": str(self.download_dir),
            "n_processes": self.n_processes,
        }
        pd.DataFrame([summary]).to_csv(self.metadata_dir / "download_summary.tsv", sep="\t", index=False)
        return summary

    # ------------------------------------------------------------------
    # Table conversion
    # ------------------------------------------------------------------

    def build_integrated_manifest(
        self,
        matched: Dict[str, pd.DataFrame],
        clinical_df: pd.DataFrame,
        common_samples: Sequence[str],
    ) -> pd.DataFrame:
        manifest = pd.DataFrame({"sample_id": list(common_samples)})
        for mod, df in matched.items():
            manifest = manifest.merge(prefix_columns(df, f"{mod}_"), on="sample_id", how="left")
            manifest[f"has_{mod}"] = manifest[f"{mod}_file_id"].notna()

        manifest = manifest.merge(clinical_df, on="sample_id", how="left", suffixes=("", "_clinical"))
        manifest["has_clinical_metadata"] = manifest["case_id"].notna()

        manifest.to_csv(self.tables_dir / "matched_sample_manifest_with_clinical.tsv", sep="\t", index=False)
        manifest.to_csv(self.tables_dir / "matched_sample_manifest_with_clinical.csv", index=False)
        self.log(f"Wrote integrated matched manifest shape={manifest.shape}")
        return manifest

    def convert_downloads_to_tables(
        self,
        matched: Dict[str, pd.DataFrame],
        clinical_df: pd.DataFrame,
        common_samples: Sequence[str],
    ) -> None:
        self.tables_dir.mkdir(parents=True, exist_ok=True)

        for mod, df in matched.items():
            self.converters.convert(mod, df, common_samples)

        self.build_integrated_manifest(matched, clinical_df, common_samples)

    # ------------------------------------------------------------------
    # Entry point
    # ------------------------------------------------------------------

    def run(self, run_downloads: bool = True, make_tables: bool = True) -> None:
        self.log(f"Project     : {self.project}")
        self.log(f"Modalities  : {', '.join(self.modalities)}")
        self.log(f"Output dir  : {self.outdir.resolve()}")
        self.log(f"gdc-client  : {self.gdc_client}")
        self.log(f"downloads   : {self.download_dir.resolve()}")
        self.log(f"n processes : {self.n_processes}")

        self.client.check_status()

        matched, common_samples = self.build_matched_metadata()

        if not common_samples:
            raise RuntimeError(f"No matched samples found across: {', '.join(self.modalities)}")

        case_ids = sorted({tcga_case_id(sid) for sid in common_samples if tcga_case_id(sid)})
        cases = self.client.fetch_case_metadata(self.project, case_ids)

        (self.clinical_dir / "matched_cases_expanded.json").write_text(
            json.dumps(cases, indent=2), encoding="utf-8"
        )

        clinical_df = self.clinical.build(cases, common_samples, self.project)
        combined_manifest = self.create_manifests(matched)

        if run_downloads:
            self.run_gdc_client_with_resume(combined_manifest)
        else:
            self.log("--no-download was set; skipping gdc-client download.")

        if make_tables:
            self.convert_downloads_to_tables(
                matched=matched,
                clinical_df=clinical_df,
                common_samples=common_samples,
            )
        else:
            self.log("--no-tables was set; skipping table conversion.")

        self.log("\nDone.")
        self.log(f"Metadata : {self.metadata_dir.resolve()}")
        self.log(f"Manifests: {self.manifest_dir.resolve()}")
        self.log(f"Downloads: {self.download_dir.resolve()}")
        self.log(f"Tables   : {self.tables_dir.resolve()}")
