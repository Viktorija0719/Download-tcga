from __future__ import annotations

from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence

import pandas as pd

from .utils import flatten_dict, tcga_sample_id, tcga_sample_type_code, write_dataframe_both


class ClinicalBuilder:
    """Builds clinical TSV/CSV tables from raw GDC case JSON."""

    def __init__(
        self,
        clinical_dir: Path,
        tables_dir: Path,
        metadata_dir: Path,
        log_fn: Callable[[str], None] = print,
    ) -> None:
        self.clinical_dir = clinical_dir
        self.tables_dir = tables_dir
        self.metadata_dir = metadata_dir
        self._log = log_fn

    def log(self, msg: str) -> None:
        self._log(msg)

    def _write(self, df: pd.DataFrame, stem: str, outdir: Path, index: bool = False) -> None:
        write_dataframe_both(df, stem, outdir, index=index, log_fn=self._log)

    def normalize_nested_records(
        self, cases: Sequence[Dict], list_field: str, record_prefix: str
    ) -> pd.DataFrame:
        rows: List[Dict] = []
        for case in cases:
            base = {
                "case_submitter_id": case.get("submitter_id", ""),
                "gdc_case_uuid": case.get("case_id", ""),
            }
            for record in case.get(list_field) or []:
                row = dict(base)
                row.update(flatten_dict(record, prefix=record_prefix))
                rows.append(row)
        return pd.DataFrame(rows)

    def normalize_treatment_records(self, cases: Sequence[Dict]) -> pd.DataFrame:
        rows: List[Dict] = []
        for case in cases:
            base = {
                "case_submitter_id": case.get("submitter_id", ""),
                "gdc_case_uuid": case.get("case_id", ""),
            }
            for diagnosis in case.get("diagnoses") or []:
                diag_base = dict(base)
                diag_base["diagnosis_id"] = diagnosis.get("diagnosis_id", "")
                diag_base["diagnosis_submitter_id"] = diagnosis.get("submitter_id", "")
                for treatment in diagnosis.get("treatments") or []:
                    row = dict(diag_base)
                    row.update(flatten_dict(treatment, prefix="treatment"))
                    rows.append(row)
        return pd.DataFrame(rows)

    def build(
        self,
        cases: Sequence[Dict],
        common_samples: Sequence[str],
        project: str,
    ) -> pd.DataFrame:
        common_set = set(common_samples)

        # Case-level flat table
        cases_flat_all = pd.json_normalize(cases, sep=".")
        if cases_flat_all.empty:
            cases_flat = pd.DataFrame()
        else:
            list_like_cols = [
                col for col in cases_flat_all.columns
                if cases_flat_all[col].apply(lambda x: isinstance(x, (list, dict))).any()
            ]
            cases_flat = cases_flat_all.drop(columns=list_like_cols).rename(columns={
                "submitter_id": "case_submitter_id",
                "case_id": "gdc_case_uuid",
            })
        self._write(cases_flat, "matched_cases_flat", outdir=self.clinical_dir)

        # Sample-level table with demographic + first-diagnosis summary
        sample_rows: List[Dict] = []
        for case in cases:
            demo = case.get("demographic") or {}
            dx0 = (case.get("diagnoses") or [{}])[0]
            for sample in case.get("samples") or []:
                sid_full = sample.get("submitter_id")
                sid16 = tcga_sample_id(sid_full)
                if sid16 not in common_set:
                    continue
                sample_rows.append({
                    "sample_id": sid16,
                    "sample_submitter_id_full": sid_full,
                    "case_id": case.get("submitter_id"),
                    "gdc_case_uuid": case.get("case_id"),
                    "project_id": (case.get("project") or {}).get("project_id"),
                    "sample_type": sample.get("sample_type"),
                    "sample_type_code": tcga_sample_type_code(sid_full),
                    "tissue_type": sample.get("tissue_type"),
                    "preservation_method": sample.get("preservation_method"),
                    "gender": demo.get("gender"),
                    "sex_at_birth": demo.get("sex_at_birth"),
                    "race": demo.get("race"),
                    "ethnicity": demo.get("ethnicity"),
                    "vital_status": demo.get("vital_status"),
                    "days_to_birth": demo.get("days_to_birth"),
                    "primary_diagnosis": dx0.get("primary_diagnosis"),
                    "tumor_stage": dx0.get("tumor_stage"),
                    "ajcc_pathologic_stage": dx0.get("ajcc_pathologic_stage"),
                    "ajcc_pathologic_t": dx0.get("ajcc_pathologic_t"),
                    "ajcc_pathologic_n": dx0.get("ajcc_pathologic_n"),
                    "ajcc_pathologic_m": dx0.get("ajcc_pathologic_m"),
                })

        samples_df = (
            pd.DataFrame(sample_rows)
            .drop_duplicates(subset=["sample_id"])
            .sort_values("sample_id")
            .reset_index(drop=True)
        )

        project_slug = project.lower().replace("-", "_")
        samples_df.to_csv(self.metadata_dir / f"{project_slug}_samples.tsv", sep="\t", index=False)
        self._write(samples_df, "clinical_samples_matched", outdir=self.tables_dir)

        # Nested clinical sub-tables
        self._write(self.normalize_nested_records(cases, "diagnoses", "diagnosis"), "matched_diagnoses", outdir=self.clinical_dir)
        self._write(self.normalize_treatment_records(cases), "matched_treatments", outdir=self.clinical_dir)
        self._write(self.normalize_nested_records(cases, "exposures", "exposure"), "matched_exposures", outdir=self.clinical_dir)
        self._write(self.normalize_nested_records(cases, "follow_ups", "follow_up"), "matched_follow_ups", outdir=self.clinical_dir)
        self._write(self.normalize_nested_records(cases, "family_histories", "family_history"), "matched_family_histories", outdir=self.clinical_dir)

        return samples_df
