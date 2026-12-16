#!/usr/bin/env python3
"""Run Enformer for Tier-2 variants and save compact claim-level metrics only."""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
from collections import defaultdict
from statistics import mean, median
from typing import Any

import numpy as np
import pandas as pd
import torch
from enformer_pytorch import from_pretrained

from Alphabet_seq_enc import Alphabet_N_seq_enc
from enformer_safe_gamma import apply_safe_gamma_patch
import enformer_utils_updated as efut
from run_enformer import process_batch
from pik3ca_background_qc import ReadOnlyFasta, assert_unique_alleles, sha256, validate_metrics


PIK3CA_TSS = 179148357
MUTATION_BIN_0BASED = 447
WINDOW_HALF = 2
ENFORMER_N_BINS = 896
FOCAL_MUT_ID = "chr3:179203524:179203524:G:C:PIK3CA"


CLAIMS = [{'claim_id': 'cage_tss_window_log', 'source': 'cage', 'family': 'cage', 'window': 'tss', 'scale': 'log10', 'expected': 'positive', 'description': 'CAGE expression proxy near PIK3CA TSS'}, {'claim_id': 'promoter_histone_tss_window_raw', 'source': 'noncage', 'family': 'promoter_histone', 'window': 'tss', 'scale': 'raw', 'expected': 'positive', 'description': 'Promoter histone near PIK3CA TSS'}]


def read_csv(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: pathlib.Path, rows: list[dict[str, Any]]) -> None:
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


def is_true(value: Any) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def safe_float(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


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






def make_windows(delta: np.ndarray, width: int | None = None) -> np.ndarray:
    if width is None:
        width = 2 * WINDOW_HALF + 1
    cumsum = np.cumsum(delta, axis=0, dtype=np.float64)
    return cumsum[width - 1 :, :] - np.vstack([np.zeros((1, delta.shape[1])), cumsum[:-width, :]])


def summarize_values(values: list[float], expected: str) -> dict[str, Any]:
    clean = [v for v in values if math.isfinite(v)]
    n = len(clean)
    n_pos = sum(v > 0 for v in clean)
    n_neg = sum(v < 0 for v in clean)
    expected_count = n_pos if expected == "positive" else (n_neg if expected == "negative" else math.nan)
    expected_frac = expected_count / (n_pos + n_neg) if expected in {"positive", "negative"} and (n_pos + n_neg) else math.nan
    return {
        "n_tracks": n,
        "n_positive": n_pos,
        "n_negative": n_neg,
        "frac_positive": n_pos / n if n else math.nan,
        "expected_direction_fraction": expected_frac,
        "median_delta": median(clean) if clean else math.nan,
        "mean_delta": mean(clean) if clean else math.nan,
        "q25_delta": quantile(clean, 0.25),
        "q75_delta": quantile(clean, 0.75),
        "min_delta": min(clean) if clean else math.nan,
        "max_delta": max(clean) if clean else math.nan,
    }


def pred_start_for_center(pos: int) -> int:
    return pos - (efut.Enformer_predict_len // 2) + 1


def pos_to_bin0(pred_start: int, pos: int) -> int:
    return (pos - pred_start) // efut.Enformer_NTs_per_bin


def window_start_for_variant(row: dict[str, Any], window: str, tss_pos: int) -> tuple[int | None, bool]:
    if window != "tss":
        raise ValueError(window)
    center_pos = int(row["Start_Position"])
    tss_bin = pos_to_bin0(pred_start_for_center(center_pos), tss_pos)
    valid = WINDOW_HALF <= tss_bin < ENFORMER_N_BINS - WINDOW_HALF
    return (tss_bin - WINDOW_HALF if valid else None), valid


def tss_pos_for_variant(row: dict[str, Any], default_tss_pos: int) -> int:
    """Use a row-specific target-transcript TSS when available.

    Matched-context null variants span genes and transcripts; use each frozen
    target-transcript TSS for the five-bin window.
    """
    for key in ("target_tss_pos", "tss_pos", "TSS"):
        value = row.get(key, "")
        if value is None or str(value).strip() == "":
            continue
        try:
            return int(float(value))
        except (TypeError, ValueError):
            continue
    return int(default_tss_pos)


def load_track_groups(cage_tracks: pathlib.Path, noncage_tracks: pathlib.Path) -> dict[tuple[str, str, str, str], list[int]]:
    rows_by_source: dict[str, list[dict[str, Any]]] = {"cage": [], "noncage": []}
    for row in read_csv(cage_tracks):
        rows_by_source["cage"].append(
            {
                "source": "cage",
                "track_idx": int(row["track_index"]),
                "analysis_category": row["analysis_category"],
                "Cancer": is_true(row["Cancer"]),
                "family": "cage",
            }
        )
    for row in read_csv(noncage_tracks):
        family = row["mechanistic_family"]
        if family != "promoter_histone":
            continue
        rows_by_source["noncage"].append(
            {
                "source": "noncage",
                "track_idx": int(row["track_idx"]),
                "analysis_category": row["analysis_category"],
                "Cancer": is_true(row["Cancer"]),
                "family": family,
            }
        )

    groups: dict[tuple[str, str, str, str], set[int]] = defaultdict(set)
    for claim in CLAIMS:
        for row in rows_by_source[claim["source"]]:
            if row["family"] != claim["family"]:
                continue
            groups[(claim["claim_id"], "all_tracks", row["analysis_category"], claim["expected"])].add(row["track_idx"])
            if row["Cancer"]:
                groups[(claim["claim_id"], "cancer_tracks", row["analysis_category"], claim["expected"])].add(row["track_idx"])
    return {key: sorted(val) for key, val in groups.items()}


def claim_by_id() -> dict[str, dict[str, Any]]:
    return {claim["claim_id"]: claim for claim in CLAIMS}


def compute_claim_rows_for_variant(
    variant_row: dict[str, Any],
    raw_delta: np.ndarray,
    cage_delta: np.ndarray,
    groups: dict[tuple[str, str, str, str], list[int]],
    tss_pos: int,
) -> list[dict[str, Any]]:
    raw_windows = make_windows(raw_delta)
    cage_windows = make_windows(cage_delta)
    claims = claim_by_id()
    out = []
    for (claim_id, cohort, category, expected), track_indices in groups.items():
        claim = claims[claim_id]
        window_start, window_valid = window_start_for_variant(variant_row, claim["window"], tss_pos)
        if not window_valid or window_start is None:
            continue
        matrix = cage_windows if claim["source"] == "cage" else raw_windows
        values = [float(matrix[window_start, idx]) for idx in track_indices]
        stats = summarize_values(values, expected)
        out.append(
            {
                "mut_id": variant_row["mut_id"],
                "source_pool": variant_row.get("source_pool", ""),
                "is_focal": int(is_true(variant_row.get("is_focal", 0)) or variant_row["mut_id"] == FOCAL_MUT_ID),
                "Chromosome": variant_row["Chromosome"],
                "Start_Position": int(variant_row["Start_Position"]),
                "End_Position": int(variant_row["End_Position"]),
                "ref_allele": variant_row["ref_allele"],
                "mut_allele": variant_row["mut_allele"],
                "target_tss_pos": tss_pos,
                "target_tss_chrom": variant_row.get("target_tss_chrom", variant_row.get("Chromosome", "")),
                "target_transcript_strand": variant_row.get("target_transcript_strand", variant_row.get("Strand", "")),
                "target_transcript_id": variant_row.get("Transcript stable ID", ""),
                "target_gene": variant_row.get("Gene", ""),
                "distance_to_tss_bp": variant_row.get("distance_to_tss_bp", ""),
                "claim_id": claim_id,
                "description": claim["description"],
                "cohort": cohort,
                "analysis_category": category,
                "source": claim["source"],
                "family": claim["family"],
                "window": claim["window"],
                "scale": claim["scale"],
                "expected_direction": expected,
                "window_valid": int(window_valid),
                "window_start_bin_0based": window_start,
                "window_end_bin_0based": window_start + 2 * WINDOW_HALF,
                **stats,
            }
        )
    return out


def load_variants(path: pathlib.Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    required = {
        "mut_id",
        "Chromosome",
        "Start_Position",
        "End_Position",
        "ref_allele",
        "mut_allele",
        "Gene",
        "ENSG",
        "Strand",
        "Variant_Type",
        "Transcript stable ID",
    }
    missing = sorted(required - set(df.columns))
    if missing:
        raise ValueError(f"Variant table missing required columns: {missing}")
    assert_unique_alleles(df.to_dict('records'))
    return df


def main() -> None:
    global WINDOW_HALF
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants_path", required=True, type=pathlib.Path)
    parser.add_argument("--out_dir", required=True, type=pathlib.Path)
    parser.add_argument("--cage_tracks_csv", required=True, type=pathlib.Path)
    parser.add_argument("--noncage_tracks_csv", required=True, type=pathlib.Path)
    parser.add_argument(
        "--genome_chr_dir",
        required=True,
        type=pathlib.Path,
        help="Directory containing chromosome FASTA files.",
    )
    parser.add_argument("--tss_pos", type=int, default=PIK3CA_TSS)
    parser.add_argument(
        "--window_half",
        type=int,
        default=WINDOW_HALF,
        help="Half-width in Enformer bins for TSS windows. 2 means 5 bins, 3 means 7 bins, 4 means 9 bins.",
    )
    parser.add_argument("--batch_size", type=int, default=2)
    parser.add_argument("--candidate_start", type=int, default=0)
    parser.add_argument("--candidate_stop", type=int, default=None)
    parser.add_argument('--run_manifest', type=pathlib.Path,
                        help='Frozen corrected-background manifest; enables strict provenance and sequence checks.')
    parser.add_argument('--model_revision', default='affe5713ae9017460706a44108289b13c5fee16c')
    parser.add_argument('--local_files_only', action='store_true')
    parser.add_argument(
        "--device",
        default="cpu",
        choices=["cuda", "cpu"],
        help="Execution device. The frozen July 2026 manuscript runs used cpu; GPU arithmetic is a separate diagnostic.",
    )
    parser.add_argument(
        "--cpu_threads",
        type=int,
        default=8,
        help="Torch CPU thread count; 8 reproduces the historical execution setting. 0 keeps the runtime default.",
    )
    args = parser.parse_args()

    for option, path in (
        ("--variants_path", args.variants_path),
        ("--cage_tracks_csv", args.cage_tracks_csv),
        ("--noncage_tracks_csv", args.noncage_tracks_csv),
    ):
        if not path.is_file():
            parser.error(f"{option} is not a file: {path}")
    if not args.genome_chr_dir.is_dir():
        parser.error(f"--genome_chr_dir is not a directory: {args.genome_chr_dir}")

    WINDOW_HALF = int(args.window_half)

    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("Requested --device cuda but torch.cuda.is_available() is false")
    if args.device == "cpu" and args.cpu_threads > 0:
        torch.set_num_threads(args.cpu_threads)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    variants = load_variants(args.variants_path).reset_index(drop=True)
    candidate_stop = len(variants) if args.candidate_stop is None else min(args.candidate_stop, len(variants))
    variants = variants.iloc[args.candidate_start:candidate_stop].reset_index(drop=True)

    groups = load_track_groups(args.cage_tracks_csv, args.noncage_tracks_csv)
    expected = {key[:3]: len(indices) for key, indices in groups.items()}
    manifest = json.loads(args.run_manifest.read_text()) if args.run_manifest else None
    if manifest:
        if manifest.get('device', args.device) != args.device:
            raise ValueError('Execution backend differs from frozen manifest')
        if args.device == 'cpu' and manifest.get('cpu_threads', args.cpu_threads) != args.cpu_threads:
            raise ValueError('CPU thread setting differs from frozen manifest')
        for name, digest in manifest.get('code_sha256', {}).items():
            if sha256(pathlib.Path(__file__).parent / name) != digest:
                raise ValueError(f'Code changed since manifest was frozen: {name}')
        if manifest['model_revision'] != args.model_revision or manifest['window_half'] != WINDOW_HALF:
            raise ValueError('Model revision/window differs from frozen manifest')
        if expected != {tuple(g['key']): g['n_tracks'] for g in manifest['required_groups']}:
            raise ValueError('Track groups differ from frozen manifest')
        for kind, path in [('cage',args.cage_tracks_csv),('noncage',args.noncage_tracks_csv)]:
            if sha256(path) != manifest[kind+'_tracks_sha256']:
                raise ValueError(f'{kind} track file differs from frozen manifest')
    fasta = ReadOnlyFasta(args.genome_chr_dir, args.run_manifest.parent / 'fasta_index') if manifest else None
    one_hot_encoder = Alphabet_N_seq_enc(alphabet="ACGT", non_char="N", non_char_val=0.0).one_hot_enc_seq
    if args.device == "cuda":
        apply_safe_gamma_patch()
    enformer = from_pretrained("EleutherAI/enformer-official-rough", use_tf_gamma=False,
                              revision=args.model_revision, local_files_only=args.local_files_only)
    enformer = enformer.to(args.device)
    enformer.eval()
    torch.set_float32_matmul_precision("high")

    metric_rows: list[dict[str, Any]] = []
    status_rows: list[dict[str, Any]] = []
    for start in range(0, len(variants), args.batch_size):
        end = min(start + args.batch_size, len(variants))
        batch = variants.iloc[start:end].copy().reset_index(drop=True)
        if fasta:
            accepted_indices = []
            for j, row in batch.iterrows():
                reason = fasta.preflight(row)
                if reason == 'ok':
                    accepted_indices.append(j)
                else:
                    status_rows.append({'mut_id': row['mut_id'], 'status': 'rejected', 'reason': reason})
            batch = batch.loc[accepted_indices].reset_index(drop=True)
            if batch.empty:
                continue
        input_arrays, mut_ids = process_batch(batch, args.genome_chr_dir, one_hot_encoder)
        requested_ids = {str(row["mut_id"]) for _, row in batch.iterrows()}
        returned_ids = set(mut_ids)
        for skipped_id in sorted(requested_ids - returned_ids):
            status_rows.append({"mut_id": skipped_id, "status": "skipped_by_process_batch"})
        if not mut_ids:
            continue
        row_by_id = {str(row["mut_id"]): row.to_dict() for _, row in batch.iterrows()}
        x = torch.tensor(np.concatenate(input_arrays, axis=0), dtype=torch.float32, device=args.device)
        with torch.inference_mode():
            preds = enformer(x, head="human")
        pred = preds.detach().cpu().to(torch.float32).numpy().reshape(len(mut_ids), 4, preds.shape[1], preds.shape[2])
        for i, mut_id in enumerate(mut_ids):
            ref_forward = pred[i, 0]
            mut_forward = pred[i, 1]
            ref_reverse = pred[i, 2]
            mut_reverse = pred[i, 3]
            raw_delta = 0.5 * ((mut_forward - ref_forward) + (mut_reverse - ref_reverse))
            cage_delta = 0.5 * (
                (np.log10(1.0 + mut_forward) - np.log10(1.0 + ref_forward))
                + (np.log10(1.0 + mut_reverse) - np.log10(1.0 + ref_reverse))
            )
            row_tss_pos = tss_pos_for_variant(row_by_id[mut_id], args.tss_pos)
            computed = compute_claim_rows_for_variant(row_by_id[mut_id], raw_delta, cage_delta, groups, row_tss_pos)
            validate_metrics(computed, expected, row_by_id[mut_id] if manifest else None)
            metric_rows.extend(computed)
            status_rows.append({"mut_id": mut_id, "status": "ok"})
        del x, preds
        if args.device == "cuda":
            torch.cuda.empty_cache()

    write_csv(args.out_dir / "variant_claim_metrics.csv", metric_rows)
    write_csv(args.out_dir / "variant_run_status.csv", status_rows)
    summary = {
        "variants_path": str(args.variants_path),
        "out_dir": str(args.out_dir),
        "candidate_start": args.candidate_start,
        "candidate_stop": candidate_stop,
        "n_variants_requested": int(len(variants)),
        "n_status_rows": len(status_rows),
        "n_metric_rows": len(metric_rows),
        "batch_size": args.batch_size,
        "device": args.device,
        "cpu_threads": int(args.cpu_threads),
        "saved_raw_outputs": False,
        "model_revision": args.model_revision,
        "use_tf_gamma": False,
        "window_half": WINDOW_HALF,
        "variants_sha256": sha256(args.variants_path),
        "cage_tracks_sha256": sha256(args.cage_tracks_csv),
        "noncage_tracks_sha256": sha256(args.noncage_tracks_csv),
        "run_manifest_sha256": sha256(args.run_manifest) if args.run_manifest else None,
        "outputs": {
            "variant_claim_metrics": str(args.out_dir / "variant_claim_metrics.csv"),
            "variant_run_status": str(args.out_dir / "variant_run_status.csv"),
        },
    }
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
