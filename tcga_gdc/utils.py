from __future__ import annotations

import json
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence

import pandas as pd


def tcga_sample_id(x: object) -> Optional[str]:
    return x[:16] if isinstance(x, str) and len(x) >= 16 else None


def tcga_case_id(x: object) -> Optional[str]:
    return x[:12] if isinstance(x, str) and len(x) >= 12 else None


def tcga_sample_type_code(x: object) -> Optional[str]:
    return x[13:15] if isinstance(x, str) and len(x) >= 15 else None


def chunked(seq: Sequence[str], size: int) -> Iterable[List[str]]:
    seq = list(seq)
    for i in range(0, len(seq), size):
        yield seq[i : i + size]


def flatten_dict(d: Dict, prefix: str = "", sep: str = ".") -> Dict:
    out: Dict[str, object] = {}
    for key, value in (d or {}).items():
        new_key = f"{prefix}{sep}{key}" if prefix else str(key)
        if isinstance(value, dict):
            out.update(flatten_dict(value, new_key, sep=sep))
        elif isinstance(value, list):
            out[new_key] = json.dumps(value, ensure_ascii=False)
        else:
            out[new_key] = value
    return out


def write_dataframe_both(
    df: pd.DataFrame,
    stem: str,
    outdir: Path,
    index: bool = False,
    log_fn: Callable[[str], None] = print,
) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    df.to_csv(outdir / f"{stem}.tsv", sep="\t", index=index)
    df.to_csv(outdir / f"{stem}.csv", index=index)
    log_fn(f"Wrote {outdir / f'{stem}.tsv'} shape={df.shape}")
    log_fn(f"Wrote {outdir / f'{stem}.csv'} shape={df.shape}")
