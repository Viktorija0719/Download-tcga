#!/usr/bin/env python3
"""
Entry point for TCGA multi-omics download.

Usage examples:
  python run_tcga_download.py --outdir my_tcga_brca_run --project TCGA-BRCA
  python run_tcga_download.py --outdir my_tcga_luad_run --project TCGA-LUAD
  python run_tcga_download.py --outdir my_run --project TCGA-BRCA --no-download
  python -m tcga_gdc --outdir my_run --project TCGA-BRCA
"""
from tcga_gdc.cli import main

raise SystemExit(main())
