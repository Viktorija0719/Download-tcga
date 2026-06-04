from __future__ import annotations

import argparse
from pathlib import Path
from typing import Optional, Sequence

from .filters import AVAILABLE_MODALITIES, DEFAULT_MODALITIES
from .workflow import GDCWorkflow


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download matched TCGA multi-omics data and build CSV/TSV tables.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=f"""
Available modalities: {', '.join(AVAILABLE_MODALITIES)}

Examples:
  # Default: RNA + miRNA + SNV
  python run_tcga_download.py --outdir my_brca_run --project TCGA-BRCA

  # RNA + miRNA + SNV + methylation
  python run_tcga_download.py --outdir my_brca_run --project TCGA-BRCA \\
      --modalities rna mirna snv methylation

  # Lung adenocarcinoma, RNA only (skip download, convert from existing files)
  python run_tcga_download.py --outdir my_luad_run --project TCGA-LUAD \\
      --modalities rna --no-download
""",
    )
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--project", default="TCGA-BRCA", help="GDC project ID (default: TCGA-BRCA)")
    parser.add_argument(
        "--modalities",
        nargs="+",
        default=list(DEFAULT_MODALITIES),
        choices=AVAILABLE_MODALITIES,
        metavar="MODALITY",
        help=f"Modalities to download and intersect. Choices: {', '.join(AVAILABLE_MODALITIES)}. Default: {' '.join(DEFAULT_MODALITIES)}",
    )
    parser.add_argument("--gdc-client", default=None, help="Path to gdc-client executable")
    parser.add_argument("--n-processes", type=int, default=8, help="gdc-client parallel processes (default: 8)")
    parser.add_argument("--retry-amount", type=int, default=8, help="gdc-client retry amount (default: 8)")
    parser.add_argument("--wait-time", type=int, default=8, help="gdc-client wait time in seconds (default: 8)")
    parser.add_argument("--max-rounds", type=int, default=4, help="Workflow-level resume rounds (default: 4)")
    parser.add_argument("--request-timeout", type=int, default=300, help="HTTP request timeout in seconds (default: 300)")
    parser.add_argument("--no-download", action="store_true", help="Skip gdc-client download")
    parser.add_argument("--no-tables", action="store_true", help="Skip table conversion")
    parser.add_argument(
        "--include-non-primary-tumor",
        action="store_true",
        help="Do not restrict to sample type code 01 (Primary Tumor only)",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    GDCWorkflow(
        outdir=Path(args.outdir),
        project=args.project,
        modalities=args.modalities,
        request_timeout=args.request_timeout,
        gdc_client=args.gdc_client,
        n_processes=args.n_processes,
        retry_amount=args.retry_amount,
        wait_time=args.wait_time,
        max_rounds=args.max_rounds,
        primary_tumor_only=not args.include_non_primary_tumor,
    ).run(run_downloads=not args.no_download, make_tables=not args.no_tables)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
