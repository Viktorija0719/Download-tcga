from __future__ import annotations

from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import pandas as pd

from .utils import tcga_case_id, write_dataframe_both


# ---------------------------------------------------------------------------
# File readers (stateless helpers)
# ---------------------------------------------------------------------------

def read_tsv_auto(path: Path, comment: Optional[str] = "#", low_memory: bool = False) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", comment=comment, compression="infer", low_memory=low_memory)


def choose_column(
    columns: Sequence[str],
    preferred: Sequence[str],
    contains_any: Optional[Sequence[str]] = None,
) -> Optional[str]:
    columns = list(columns)
    for name in preferred:
        if name in columns:
            return name
    if contains_any:
        for col in columns:
            if any(token.lower() in col.lower() for token in contains_any):
                return col
    return None


def prefix_columns(df: pd.DataFrame, prefix: str, keep: Sequence[str] = ("sample_id",)) -> pd.DataFrame:
    return df.rename(columns={col: f"{prefix}{col}" for col in df.columns if col not in keep})


def read_star_counts_file(
    path: Path,
    count_column: str = "unstranded",
    log_fn: Callable[[str], None] = print,
) -> Tuple[pd.Series, pd.DataFrame]:
    df = read_tsv_auto(path)
    if "gene_id" not in df.columns:
        raise ValueError(f"'gene_id' column not found in RNA file: {path}")

    if count_column not in df.columns:
        candidates = [c for c in df.columns if c.lower() in {"unstranded", "stranded_first", "stranded_second"}]
        if not candidates:
            raise ValueError(f"Could not find RNA count column in: {path}")
        count_column = candidates[0]
        log_fn(f"Using RNA count column '{count_column}' for {path.name}")

    df = df[df["gene_id"].astype(str).str.startswith("ENSG")].copy()
    annot_cols = [c for c in ["gene_id", "gene_name", "gene_type"] if c in df.columns]
    annot = df[annot_cols].drop_duplicates(subset=["gene_id"]).copy()

    counts = df[["gene_id", count_column]].copy()
    counts[count_column] = pd.to_numeric(counts[count_column], errors="coerce").fillna(0).astype("int64")
    counts = counts.drop_duplicates(subset=["gene_id"]).set_index("gene_id")[count_column]
    return counts, annot


def read_mirna_quant_file(path: Path) -> Tuple[pd.Series, Optional[pd.Series]]:
    df = read_tsv_auto(path)

    id_col = choose_column(df.columns, ["miRNA_ID", "mirna_id", "miRNA", "miRNA_ID "], contains_any=["mirna"])
    if id_col is None:
        id_col = df.columns[0]

    count_col = choose_column(df.columns, ["read_count", "reads", "count"], contains_any=["read_count", "read count"])
    if count_col is None:
        raise ValueError(f"Could not identify miRNA read-count column in: {path}")

    rpm_col = choose_column(
        df.columns,
        ["reads_per_million_miRNA_mapped", "RPM", "rpm"],
        contains_any=["reads_per_million", "million", "rpm"],
    )

    df = df.copy()
    df[id_col] = df[id_col].astype(str)

    counts = (
        df[[id_col, count_col]]
        .assign(**{count_col: pd.to_numeric(df[count_col], errors="coerce").fillna(0).astype("int64")})
        .drop_duplicates(subset=[id_col])
        .set_index(id_col)[count_col]
        .rename_axis("miRNA_ID")
    )

    rpm = None
    if rpm_col is not None:
        rpm = (
            df[[id_col, rpm_col]]
            .assign(**{rpm_col: pd.to_numeric(df[rpm_col], errors="coerce")})
            .drop_duplicates(subset=[id_col])
            .set_index(id_col)[rpm_col]
            .rename_axis("miRNA_ID")
        )

    return counts, rpm


def _read_methylation_file(path: Path) -> Tuple[pd.DataFrame, str, str]:
    """
    Read a GDC SeSAMe methylation beta-value file.

    GDC files come in two layouts:
      - No header: two bare columns (probe_id, beta_value), first row is data
      - With header: first row is 'Composite Element REF', 'Beta_value', [annot cols...]

    Detection: read one row without a header; if the first cell looks like a
    CpG probe ID (starts with 'cg' or 'ch'), there is no header.
    Returns (df, probe_col_name, value_col_name).
    """
    probe_col_candidates = ["Composite Element REF", "probe_id", "probeID", "id"]
    value_col_candidates = ["Beta_value", "beta_value", "Beta_Value"]

    # Peek at the first row to detect whether a header exists
    peek = pd.read_csv(path, sep="\t", header=None, compression="infer", nrows=1)
    first_cell = str(peek.iloc[0, 0]).strip().lower()
    has_header = not (first_cell.startswith("cg") or first_cell.startswith("ch"))

    if has_header:
        df = pd.read_csv(path, sep="\t", header=0, compression="infer",
                         comment="#", low_memory=False)
        df.columns = [c.lstrip("#").strip() for c in df.columns]
        probe_col = choose_column(df.columns, probe_col_candidates) or df.columns[0]
        value_col = choose_column(df.columns, value_col_candidates, contains_any=["beta"])
        if value_col is None:
            if len(df.columns) >= 2:
                value_col = df.columns[1]
            else:
                raise ValueError(f"Cannot find beta value column. Columns: {list(df.columns)}")
    else:
        # No header: col 0 = probe IDs, col 1 = beta values
        df = pd.read_csv(path, sep="\t", header=None, compression="infer", low_memory=False)
        df.columns = list(range(len(df.columns)))
        probe_col = 0
        value_col = 1

    return df, probe_col, value_col


def build_variant_id_from_maf(maf: pd.DataFrame) -> pd.Series:
    required = ["Chromosome", "Start_Position", "End_Position", "Reference_Allele", "Tumor_Seq_Allele2"]
    if any(c not in maf.columns for c in required):
        return pd.Series([f"variant_{i}" for i in range(len(maf))], index=maf.index)
    return (
        maf["Chromosome"].astype(str) + ":"
        + maf["Start_Position"].astype(str) + "-"
        + maf["End_Position"].astype(str) + ":"
        + maf["Reference_Allele"].astype(str) + ">"
        + maf["Tumor_Seq_Allele2"].astype(str)
    )


# ---------------------------------------------------------------------------
# Converter class — orchestrates per-modality conversion
# ---------------------------------------------------------------------------

class Converters:
    """Converts downloaded GDC files into analysis-ready matrices."""

    def __init__(
        self,
        download_dir: Path,
        tables_dir: Path,
        log_fn: Callable[[str], None] = print,
    ) -> None:
        self.download_dir = download_dir
        self.tables_dir = tables_dir
        self._log = log_fn

    def log(self, msg: str) -> None:
        self._log(msg)

    def _write(self, df: pd.DataFrame, stem: str, index: bool = True) -> None:
        write_dataframe_both(df, stem, self.tables_dir, index=index, log_fn=self._log)

    def find_downloaded_file(self, row: pd.Series) -> Optional[Path]:
        file_id = str(row.get("file_id", ""))
        file_name = str(row.get("file_name", ""))

        for path in [self.download_dir / file_id / file_name, self.download_dir / file_name]:
            if path.exists() and path.is_file():
                return path

        if file_name and self.download_dir.exists():
            matches = list(self.download_dir.rglob(file_name))
            if matches:
                return matches[0]

        if file_id:
            id_dir = self.download_dir / file_id
            if id_dir.exists():
                files = [p for p in id_dir.rglob("*") if p.is_file() and not p.name.endswith(".partial")]
                if files:
                    # Prefer the file whose name best matches the expected file_name;
                    # avoids picking up annotations.txt or other GDC metadata files.
                    if file_name:
                        stem = Path(file_name).stem.split(".")[0]
                        files.sort(key=lambda p: (0 if stem in p.name else 1, p.name))
                    return files[0]

        return None

    def convert_rna(
        self, rna_match: pd.DataFrame, common_samples: Sequence[str]
    ) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]:
        self.log("Converting RNA files...")
        count_series: Dict[str, pd.Series] = {}
        annotations: List[pd.DataFrame] = []
        missing: List[Dict] = []
        failed: List[Dict] = []

        for _, row in rna_match.iterrows():
            sid = row["sample_id"]
            path = self.find_downloaded_file(row)
            if path is None:
                missing.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"]})
                continue
            try:
                counts, annot = read_star_counts_file(path, log_fn=self.log)
                count_series[sid] = counts
                annotations.append(annot)
            except Exception as exc:
                failed.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"], "error": str(exc)})

        pd.DataFrame(missing).to_csv(self.tables_dir / "rna_missing_downloaded_files.tsv", sep="\t", index=False)
        pd.DataFrame(failed).to_csv(self.tables_dir / "rna_failed_parse_files.tsv", sep="\t", index=False)

        rna_counts = rna_gene_annotation = None
        if count_series:
            rna_counts = pd.DataFrame(count_series).reindex(columns=list(common_samples))
            rna_counts.index.name = "gene_id"
            self._write(rna_counts, "rna_counts_unstranded", index=True)

            rna_gene_annotation = (
                pd.concat(annotations, ignore_index=True)
                .drop_duplicates(subset=["gene_id"])
                .sort_values("gene_id")
                .reset_index(drop=True)
            )
            rna_gene_annotation.to_csv(self.tables_dir / "rna_gene_annotation.tsv", sep="\t", index=False)
            self.log(f"Wrote {self.tables_dir / 'rna_gene_annotation.tsv'} shape={rna_gene_annotation.shape}")
        else:
            self.log("No RNA count files were found/parsed.")

        self.log(f"Missing RNA files: {len(missing)}")
        self.log(f"Failed RNA parse files: {len(failed)}")
        return rna_counts, rna_gene_annotation

    def convert_mirna(
        self, mirna_match: pd.DataFrame, common_samples: Sequence[str]
    ) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]:
        self.log("Converting miRNA files...")
        count_series: Dict[str, pd.Series] = {}
        rpm_series: Dict[str, pd.Series] = {}
        missing: List[Dict] = []
        failed: List[Dict] = []

        for _, row in mirna_match.iterrows():
            sid = row["sample_id"]
            path = self.find_downloaded_file(row)
            if path is None:
                missing.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"]})
                continue
            try:
                counts, rpm = read_mirna_quant_file(path)
                count_series[sid] = counts
                if rpm is not None:
                    rpm_series[sid] = rpm
            except Exception as exc:
                failed.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"], "error": str(exc)})

        pd.DataFrame(missing).to_csv(self.tables_dir / "mirna_missing_downloaded_files.tsv", sep="\t", index=False)
        pd.DataFrame(failed).to_csv(self.tables_dir / "mirna_failed_parse_files.tsv", sep="\t", index=False)

        mirna_counts = mirna_rpm = None
        if count_series:
            mirna_counts = pd.DataFrame(count_series).reindex(columns=list(common_samples))
            mirna_counts.index.name = "miRNA_ID"
            self._write(mirna_counts, "mirna_read_counts", index=True)
        else:
            self.log("No miRNA count files were found/parsed.")

        if rpm_series:
            mirna_rpm = pd.DataFrame(rpm_series).reindex(columns=list(common_samples))
            mirna_rpm.index.name = "miRNA_ID"
            self._write(mirna_rpm, "mirna_rpm", index=True)
        else:
            self.log("No miRNA RPM values were found/parsed.")

        self.log(f"Missing miRNA files: {len(missing)}")
        self.log(f"Failed miRNA parse files: {len(failed)}")
        return mirna_counts, mirna_rpm

    def convert_snv(
        self, snv_match: pd.DataFrame, common_samples: Sequence[str]
    ) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]:
        self.log("Converting SNV/MAF files...")
        common_set = set(common_samples)
        snv_tables: List[pd.DataFrame] = []
        missing: List[Dict] = []
        failed: List[Dict] = []
        empty: List[Dict] = []

        for _, row in snv_match.iterrows():
            sid = row["sample_id"]
            path = self.find_downloaded_file(row)
            if path is None:
                missing.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"]})
                continue
            try:
                maf = read_tsv_auto(path, comment="#", low_memory=False)
            except Exception as exc:
                failed.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"], "error": str(exc)})
                continue

            if maf.empty:
                empty.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"]})
                continue

            maf = maf.copy()
            maf["matched_sample_id"] = sid
            maf["matched_case_id"] = tcga_case_id(sid)
            maf["source_file_id"] = row["file_id"]
            maf["source_file_name"] = row["file_name"]

            if "Tumor_Sample_Barcode" in maf.columns:
                maf["sample_id_from_maf"] = maf["Tumor_Sample_Barcode"].astype(str).str[:16]
                matching = maf["sample_id_from_maf"].isin(common_set)
                if matching.any():
                    maf = maf[matching].copy()

            snv_tables.append(maf)

        pd.DataFrame(missing).to_csv(self.tables_dir / "snv_missing_downloaded_files.tsv", sep="\t", index=False)
        pd.DataFrame(failed).to_csv(self.tables_dir / "snv_failed_parse_files.tsv", sep="\t", index=False)
        pd.DataFrame(empty).to_csv(self.tables_dir / "snv_empty_files.tsv", sep="\t", index=False)

        snv_maf = snv_binary = None
        if snv_tables:
            snv_maf = pd.concat(snv_tables, ignore_index=True)
            snv_maf["variant_id"] = build_variant_id_from_maf(snv_maf)
            snv_maf.to_csv(self.tables_dir / "snv_maf_matched.tsv", sep="\t", index=False)
            snv_maf.to_csv(self.tables_dir / "snv_maf_matched.csv", index=False)
            self.log(f"Wrote combined SNV MAF table shape={snv_maf.shape}")

            sample_col = "sample_id_from_maf" if "sample_id_from_maf" in snv_maf.columns else "matched_sample_id"
            snv_maf[sample_col] = snv_maf[sample_col].fillna(snv_maf["matched_sample_id"])

            snv_binary = (pd.crosstab(snv_maf["variant_id"], snv_maf[sample_col]) > 0).astype(int)
            snv_binary = snv_binary.reindex(columns=list(common_samples), fill_value=0)
            snv_binary.index.name = "variant_id"
            self._write(snv_binary, "snv_variant_sample_binary_matrix", index=True)

            annotation_cols = [c for c in [
                "variant_id", "Hugo_Symbol", "Entrez_Gene_Id", "Chromosome",
                "Start_Position", "End_Position", "Variant_Classification",
                "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1",
                "Tumor_Seq_Allele2", "dbSNP_RS", "HGVSc", "HGVSp_Short",
            ] if c in snv_maf.columns]
            if annotation_cols:
                snv_annot = (
                    snv_maf[annotation_cols]
                    .drop_duplicates(subset=["variant_id"])
                    .sort_values("variant_id")
                    .reset_index(drop=True)
                )
                snv_annot.to_csv(self.tables_dir / "snv_variant_annotation.tsv", sep="\t", index=False)
                self.log(f"Wrote {self.tables_dir / 'snv_variant_annotation.tsv'} shape={snv_annot.shape}")
        else:
            self.log("No SNV MAF files were found/parsed.")

        self.log(f"Missing SNV files: {len(missing)}")
        self.log(f"Failed SNV parse files: {len(failed)}")
        self.log(f"Empty SNV files: {len(empty)}")
        return snv_maf, snv_binary

    def convert_methylation(
        self, methylation_match: pd.DataFrame, common_samples: Sequence[str]
    ) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]:
        """
        Build a probes × samples beta-value matrix from GDC SeSAMe methylation files.
        Returns (beta_matrix, probe_annotation).
        """
        self.log("Converting methylation files...")
        beta_series: Dict[str, pd.Series] = {}
        annot_frames: List[pd.DataFrame] = []
        missing: List[Dict] = []
        failed: List[Dict] = []

        probe_col_candidates = ["Composite Element REF", "probe_id", "probeID", "id"]
        value_col_candidates = ["Beta_value", "beta_value", "Beta_Value"]
        annot_col_candidates = ["Chromosome", "Start", "End", "Strand", "Gene_Symbol",
                                "Gene_Type", "CGI_Coordinate", "Feature_Type"]

        for _, row in methylation_match.iterrows():
            sid = row["sample_id"]
            path = self.find_downloaded_file(row)
            if path is None:
                missing.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"]})
                continue
            try:
                df, probe_col, value_col = _read_methylation_file(path)

                beta = (
                    df[[probe_col, value_col]]
                    .assign(**{value_col: pd.to_numeric(df[value_col], errors="coerce")})
                    .drop_duplicates(subset=[probe_col])
                    .set_index(probe_col)[value_col]
                    .rename_axis("probe_id")
                )
                beta_series[sid] = beta

                present_annot = [c for c in annot_col_candidates if c in df.columns]
                if present_annot and not annot_frames:
                    annot_frames.append(
                        df[[probe_col] + present_annot]
                        .drop_duplicates(subset=[probe_col])
                        .rename(columns={probe_col: "probe_id"})
                    )

            except Exception as exc:
                failed.append({
                    "sample_id": sid,
                    "file_id": row["file_id"],
                    "file_name": row["file_name"],
                    "resolved_path": str(path),
                    "error": str(exc),
                })

        pd.DataFrame(missing).to_csv(self.tables_dir / "methylation_missing_downloaded_files.tsv", sep="\t", index=False)
        pd.DataFrame(failed).to_csv(self.tables_dir / "methylation_failed_parse_files.tsv", sep="\t", index=False)

        beta_matrix = probe_annotation = None
        if beta_series:
            beta_matrix = pd.DataFrame(beta_series).reindex(columns=list(common_samples))
            beta_matrix.index.name = "probe_id"
            self._write(beta_matrix, "methylation_beta_matrix", index=True)

            if annot_frames:
                probe_annotation = annot_frames[0].sort_values("probe_id").reset_index(drop=True)
                probe_annotation.to_csv(self.tables_dir / "methylation_probe_annotation.tsv", sep="\t", index=False)
                self.log(f"Wrote {self.tables_dir / 'methylation_probe_annotation.tsv'} shape={probe_annotation.shape}")
        else:
            self.log("No methylation files were found/parsed.")

        self.log(f"Missing methylation files: {len(missing)}")
        self.log(f"Failed methylation parse files: {len(failed)}")
        return beta_matrix, probe_annotation

    def convert_cnv(
        self, cnv_match: pd.DataFrame, common_samples: Sequence[str]
    ) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]:
        """
        Build a genes × samples copy-number matrix from GDC ASCAT3 gene-level CNV files.
        Returns (copy_number_matrix, gene_annotation).
        """
        self.log("Converting CNV files...")
        cn_series: Dict[str, pd.Series] = {}
        annot_frames: List[pd.DataFrame] = []
        missing: List[Dict] = []
        failed: List[Dict] = []

        gene_col_candidates = ["gene_id", "Gene_ID", "gene", "Hugo_Symbol"]
        value_col_candidates = ["copy_number", "Copy_Number", "mean_copy_number", "CN"]
        annot_col_candidates = ["gene_name", "chromosome", "start", "end", "Hugo_Symbol"]

        for _, row in cnv_match.iterrows():
            sid = row["sample_id"]
            path = self.find_downloaded_file(row)
            if path is None:
                missing.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"]})
                continue
            try:
                df = read_tsv_auto(path, comment="#")

                gene_col = choose_column(df.columns, gene_col_candidates, contains_any=["gene"])
                if gene_col is None:
                    gene_col = df.columns[0]

                value_col = choose_column(df.columns, value_col_candidates, contains_any=["copy", "cn"])
                if value_col is None:
                    raise ValueError(f"Could not find copy-number column in: {path}")

                cn = (
                    df[[gene_col, value_col]]
                    .assign(**{value_col: pd.to_numeric(df[value_col], errors="coerce")})
                    .drop_duplicates(subset=[gene_col])
                    .set_index(gene_col)[value_col]
                    .rename_axis("gene_id")
                )
                cn_series[sid] = cn

                present_annot = [c for c in annot_col_candidates if c in df.columns]
                if present_annot and not annot_frames:
                    annot_frames.append(
                        df[[gene_col] + present_annot]
                        .drop_duplicates(subset=[gene_col])
                        .rename(columns={gene_col: "gene_id"})
                    )

            except Exception as exc:
                failed.append({"sample_id": sid, "file_id": row["file_id"], "file_name": row["file_name"], "error": str(exc)})

        pd.DataFrame(missing).to_csv(self.tables_dir / "cnv_missing_downloaded_files.tsv", sep="\t", index=False)
        pd.DataFrame(failed).to_csv(self.tables_dir / "cnv_failed_parse_files.tsv", sep="\t", index=False)

        cn_matrix = gene_annotation = None
        if cn_series:
            cn_matrix = pd.DataFrame(cn_series).reindex(columns=list(common_samples))
            cn_matrix.index.name = "gene_id"
            self._write(cn_matrix, "cnv_gene_copy_number_matrix", index=True)

            if annot_frames:
                gene_annotation = annot_frames[0].sort_values("gene_id").reset_index(drop=True)
                gene_annotation.to_csv(self.tables_dir / "cnv_gene_annotation.tsv", sep="\t", index=False)
                self.log(f"Wrote {self.tables_dir / 'cnv_gene_annotation.tsv'} shape={gene_annotation.shape}")
        else:
            self.log("No CNV files were found/parsed.")

        self.log(f"Missing CNV files: {len(missing)}")
        self.log(f"Failed CNV parse files: {len(failed)}")
        return cn_matrix, gene_annotation

    def convert(self, modality: str, match_df: pd.DataFrame, common_samples: Sequence[str]) -> None:
        """Dispatch conversion for any supported modality by name."""
        dispatch = {
            "rna": self.convert_rna,
            "mirna": self.convert_mirna,
            "snv": self.convert_snv,
            "methylation": self.convert_methylation,
            "cnv": self.convert_cnv,
        }
        fn = dispatch.get(modality)
        if fn is None:
            raise ValueError(f"No converter implemented for modality '{modality}'.")
        fn(match_df, common_samples)
