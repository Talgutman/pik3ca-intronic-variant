#!/usr/bin/env python3
"""Compute Pearson and Spearman correlation matrices for Enformer tracks (ClinVar)."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import numpy as np

try:
    from scipy.stats import rankdata
except Exception as exc:  # pragma: no cover
    rankdata = None
    _RANK_ERR = exc
else:
    _RANK_ERR = None


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute correlation matrices for Enformer track features")
    p.add_argument("--base-mem", required=True, help="Base memmap dir containing train/val/test")
    p.add_argument("--splits", default="train,val,test", help="Comma-separated split names")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--pearson", action="store_true", help="Compute Pearson correlation")
    p.add_argument("--spearman", action="store_true", help="Compute Spearman correlation")
    p.add_argument("--max-rows", type=int, default=None, help="Optional cap on total rows (debug only)")
    return p.parse_args()


def get_split_info(base_mem: Path, split: str) -> dict:
    split_dir = base_mem / split
    y_path = split_dir / "y.i8"
    if not y_path.exists():
        raise FileNotFoundError(f"Missing label file: {y_path}")
    n = y_path.stat().st_size  # int8 -> bytes == rows

    mmap_path = split_dir / "tracks_delta.f32.mmap"
    if not mmap_path.exists():
        raise FileNotFoundError(f"Missing memmap: {mmap_path}")
    size = mmap_path.stat().st_size
    if n == 0:
        raise ValueError(f"Split {split} has zero rows")
    d = size // (4 * n)
    if d * 4 * n != size:
        raise ValueError(f"Memmap size not divisible by 4*n for split {split}")

    return {"split": split, "dir": split_dir, "n": int(n), "d": int(d), "mmap": mmap_path}


def load_all_data(splits: list[dict], d: int, max_rows: int | None) -> tuple[np.ndarray, int]:
    total_n = sum(s["n"] for s in splits)
    if max_rows is not None:
        total_n = min(total_n, max_rows)
    x = np.empty((total_n, d), dtype=np.float32)

    offset = 0
    for s in splits:
        n = s["n"]
        if offset >= total_n:
            break
        take = min(n, total_n - offset)
        mm = np.memmap(s["mmap"], dtype=np.float32, mode="r", shape=(n, d))
        x[offset:offset + take] = mm[:take]
        offset += take

    return x, total_n


def compute_corr(data: np.ndarray) -> np.ndarray:
    # np.corrcoef uses float64 internally; keep output float64 for accuracy
    return np.corrcoef(data, rowvar=False)


def main() -> None:
    args = parse_args()
    if not args.pearson and not args.spearman:
        raise SystemExit("Nothing to do: specify --pearson and/or --spearman")

    base_mem = Path(args.base_mem)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    splits = [s.strip() for s in args.splits.split(",") if s.strip()]
    split_info = [get_split_info(base_mem, s) for s in splits]

    d_set = {s["d"] for s in split_info}
    if len(d_set) != 1:
        raise ValueError(f"Inconsistent feature counts across splits: {d_set}")
    d = d_set.pop()

    print(f"Splits: {', '.join(splits)}")
    print("Rows per split:", {s["split"]: s["n"] for s in split_info})
    print(f"Features (tracks): {d}")

    x, n_total = load_all_data(split_info, d, args.max_rows)
    print(f"Loaded data matrix: {x.shape} (n_total={n_total})")

    if np.isnan(x).any():
        raise ValueError("NaNs detected in features; aborting to avoid invalid correlations")

    meta = {
        "base_mem": str(base_mem),
        "splits": splits,
        "rows_per_split": {s["split"]: s["n"] for s in split_info},
        "n_total": int(n_total),
        "n_used": int(x.shape[0]),
        "d": int(d),
        "pearson": bool(args.pearson),
        "spearman": bool(args.spearman),
        "max_rows": args.max_rows,
    }

    if args.pearson:
        print("Computing Pearson correlation...")
        corr_p = compute_corr(x)
        np.save(outdir / "corr_pearson.npy", corr_p.astype(np.float32))
        del corr_p
        print("Saved corr_pearson.npy")

    if args.spearman:
        if rankdata is None:
            raise RuntimeError(f"scipy not available for rankdata: {_RANK_ERR}")
        print("Computing ranks for Spearman...")
        ranks = rankdata(x, axis=0, method="average")
        del x
        print("Computing Spearman correlation...")
        corr_s = compute_corr(ranks)
        np.save(outdir / "corr_spearman.npy", corr_s.astype(np.float32))
        del corr_s
        print("Saved corr_spearman.npy")

    (outdir / "meta.json").write_text(json.dumps(meta, indent=2))
    print(f"Wrote {outdir / 'meta.json'}")


if __name__ == "__main__":
    main()
