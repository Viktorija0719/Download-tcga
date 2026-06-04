from __future__ import annotations

from typing import Dict, List

# All modalities supported by this package.
AVAILABLE_MODALITIES: List[str] = ["rna", "mirna", "snv", "methylation", "cnv"]
DEFAULT_MODALITIES: List[str] = ["rna", "mirna", "snv"]


def modality_filters(project: str) -> Dict[str, Dict]:
    """Return GDC API filter dicts for every supported modality."""
    project_filter = {
        "op": "in",
        "content": {"field": "cases.project.project_id", "value": [project]},
    }
    open_filter = {"op": "in", "content": {"field": "access", "value": ["open"]}}

    return {
        "rna": {
            "op": "and",
            "content": [
                project_filter,
                {"op": "in", "content": {"field": "data_category", "value": ["Transcriptome Profiling"]}},
                {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}},
                {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR - Counts"]}},
                open_filter,
            ],
        },
        "mirna": {
            "op": "and",
            "content": [
                project_filter,
                {"op": "in", "content": {"field": "data_category", "value": ["Transcriptome Profiling"]}},
                {"op": "in", "content": {"field": "data_type", "value": ["miRNA Expression Quantification"]}},
                open_filter,
            ],
        },
        "snv": {
            "op": "and",
            "content": [
                project_filter,
                {"op": "in", "content": {"field": "data_category", "value": ["Simple Nucleotide Variation"]}},
                {"op": "in", "content": {"field": "data_type", "value": ["Masked Somatic Mutation"]}},
                {
                    "op": "in",
                    "content": {
                        "field": "analysis.workflow_type",
                        "value": ["Aliquot Ensemble Somatic Variant Merging and Masking"],
                    },
                },
                open_filter,
            ],
        },
        "methylation": {
            "op": "and",
            "content": [
                project_filter,
                {"op": "in", "content": {"field": "data_category", "value": ["DNA Methylation"]}},
                {"op": "in", "content": {"field": "data_type", "value": ["Methylation Beta Value"]}},
                {
                    "op": "in",
                    "content": {
                        "field": "analysis.workflow_type",
                        "value": ["SeSAMe Methylation Beta Estimation"],
                    },
                },
                open_filter,
            ],
        },
        "cnv": {
            "op": "and",
            "content": [
                project_filter,
                {"op": "in", "content": {"field": "data_category", "value": ["Copy Number Variation"]}},
                {"op": "in", "content": {"field": "data_type", "value": ["Gene Level Copy Number"]}},
                {
                    "op": "in",
                    "content": {
                        "field": "analysis.workflow_type",
                        "value": ["ASCAT3"],
                    },
                },
                open_filter,
            ],
        },
    }
