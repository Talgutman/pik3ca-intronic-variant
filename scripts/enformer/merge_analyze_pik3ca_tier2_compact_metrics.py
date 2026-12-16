#!/usr/bin/env python3
"""Merge Tier-2 compact Enformer shards and compare focal variant to null."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import mean, median
from typing import Any

from pik3ca_background_qc import allele_key


FOCAL_MUT_ID = "chr3:179203524:179203524:G:C:PIK3CA"
COMPARE_METRICS = ["median_delta"]


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def safe_float(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def is_true(value: Any) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def quantile(values: list[float], q: float) -> float:
    clean = sorted(v for v in values if math.isfinite(v))
    if not clean:
        return math.nan
    if len(clean) == 1:
        return clean[0]
    pos = (len(clean) - 1) * q
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return clean[lo]
    return clean[lo] * (hi - pos) + clean[hi] * (pos - lo)


def empirical_summary(null_values: list[float], focal: float, higher_is_stronger: bool = True) -> dict[str, Any]:
    vals = [v for v in null_values if math.isfinite(v)]
    if not vals or not math.isfinite(focal):
        return {
            "n_null": len(vals),
            "null_mean": math.nan,
            "null_median": math.nan,
            "null_q95": math.nan,
            "rank_high": math.nan,
            "percentile_high": math.nan,
            "empirical_p_high_plus1": math.nan,
        }
    high_more_extreme = sum(v >= focal for v in vals) if higher_is_stronger else sum(v <= focal for v in vals)
    percentile_high = sum(v < focal for v in vals) / len(vals) if higher_is_stronger else sum(v > focal for v in vals) / len(vals)
    return {
        "n_null": len(vals),
        "null_mean": mean(vals),
        "null_median": median(vals),
        "null_q05": quantile(vals, 0.05),
        "null_q95": quantile(vals, 0.95),
        "null_min": min(vals),
        "null_max": max(vals),
        "rank_high": high_more_extreme + 1,
        "percentile_high": percentile_high,
        "empirical_p_high_plus1": (high_more_extreme + 1) / (len(vals) + 1),
    }


def merge_shards(shards_root: Path) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, Any]]]:
    metric_rows: list[dict[str, str]] = []
    status_rows: list[dict[str, str]] = []
    shard_summaries: list[dict[str, Any]] = []
    summaries = sorted(shards_root.glob("task_*/summary.json"))
    if (shards_root / "summary.json").is_file():
        summaries.append(shards_root / "summary.json")
    if not summaries:
        raise FileNotFoundError(f"No inference summary.json found under {shards_root}")
    for summary_path in summaries:
        shard_dir = summary_path.parent
        metrics_path = shard_dir / "variant_claim_metrics.csv"
        status_path = shard_dir / "variant_run_status.csv"
        if metrics_path.exists():
            metric_rows.extend(read_csv(metrics_path))
        if status_path.exists():
            status_rows.extend(read_csv(status_path))
        try:
            shard_summaries.append(json.loads(summary_path.read_text()))
        except json.JSONDecodeError:
            shard_summaries.append({"summary_path": str(summary_path), "json_error": True})
    return metric_rows, status_rows, shard_summaries


def compare_focal_to_null(rows: list[dict[str, str]], null_pool: str, focal_mut_id: str) -> list[dict[str, Any]]:
    groups: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        key = (row["claim_id"], row["cohort"], row["analysis_category"])
        groups.setdefault(key, []).append(row)

    out = []
    for (claim_id, cohort, category), group_rows in sorted(groups.items()):
        focal_rows = [
            row
            for row in group_rows
            if row.get("mut_id") == focal_mut_id or is_true(row.get("is_focal", "0"))
        ]
        null_rows = [row for row in group_rows if row.get("source_pool") == null_pool and not is_true(row.get("is_focal", "0"))]
        if not null_rows:
            raise ValueError(f"No null rows for source pool {null_pool}: {claim_id}/{cohort}/{category}")
        if len({allele_key(row) for row in null_rows}) != len(null_rows):
            raise ValueError(f'Duplicate genomic alleles in comparison: {claim_id}/{cohort}/{category}')
        if len(focal_rows) != 1:
            raise ValueError(f'Expected one focal result: {claim_id}/{cohort}/{category}; got {len(focal_rows)}')
        focal = focal_rows[0]
        if allele_key(focal) in {allele_key(row) for row in null_rows}:
            raise ValueError('Focal allele is present in null distribution')
        for metric in COMPARE_METRICS:
            focal_value = safe_float(focal.get(metric))
            null_values = [safe_float(row.get(metric)) for row in null_rows]
            stats = empirical_summary(null_values, focal_value, higher_is_stronger=True)
            out.append(
                {
                    "claim_id": claim_id,
                    "description": focal.get("description", ""),
                    "cohort": cohort,
                    "analysis_category": category,
                    "metric": metric,
                    "focal_mut_id": focal.get("mut_id", ""),
                    "focal_value": focal_value,
                    "focal_n_tracks": focal.get("n_tracks", ""),
                    "focal_n_positive": focal.get("n_positive", ""),
                    "focal_n_negative": focal.get("n_negative", ""),
                    "null_pool": null_pool,
                    **stats,
                }
            )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards_root", required=True, type=Path)
    parser.add_argument("--out_dir", required=True, type=Path)
    parser.add_argument("--null_pool", default=None, help="Source-pool label; infer only when exactly one nonfocal pool is present.")
    parser.add_argument("--focal_mut_id", default=FOCAL_MUT_ID)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    metric_rows, status_rows, shard_summaries = merge_shards(args.shards_root)
    metric_rows.sort(key=lambda row: (row.get("mut_id", ""), row.get("claim_id", ""), row.get("cohort", ""), row.get("analysis_category", "")))
    status_rows.sort(key=lambda row: row.get("mut_id", ""))
    write_csv(args.out_dir / "tier2_variant_claim_metrics_merged.csv", metric_rows)
    write_csv(args.out_dir / "tier2_variant_run_status_merged.csv", status_rows)

    if args.null_pool is None:
        pools = {r.get("source_pool", "") for r in metric_rows if not is_true(r.get("is_focal", "0")) and r.get("mut_id") != args.focal_mut_id}
        if len(pools) != 1 or "" in pools:
            raise ValueError(f"Expected one labeled null pool; found {sorted(pools)}. Supply --null_pool explicitly.")
        args.null_pool = pools.pop()
    comparison_rows = compare_focal_to_null(metric_rows, args.null_pool, args.focal_mut_id)
    write_csv(args.out_dir / "tier2_focal_vs_null_empirical_summary.csv", comparison_rows)

    summary = {
        "shards_root": str(args.shards_root),
        "out_dir": str(args.out_dir),
        "n_shards": len(shard_summaries),
        "n_metric_rows": len(metric_rows),
        "n_status_rows": len(status_rows),
        "n_comparison_rows": len(comparison_rows),
        "null_pool": args.null_pool,
        "focal_mut_id": args.focal_mut_id,
        "outputs": {
            "merged_metrics": str(args.out_dir / "tier2_variant_claim_metrics_merged.csv"),
            "merged_status": str(args.out_dir / "tier2_variant_run_status_merged.csv"),
            "empirical_summary": str(args.out_dir / "tier2_focal_vs_null_empirical_summary.csv"),
        },
    }
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
