#!/usr/bin/env python3
"""Prepare Tier-2 matched-context TCGA SNV null variants for the PIK3CA case.

The first Tier-2 null compares the focal PIK3CA SNV against other intronic
PIK3CA SNVs. This script prepares a broader null: real TCGA SNVs in other
genes/transcripts whose local context is matched to the focal variant by
distance from the target transcript TSS, GC/context, mutation class, and
transcript orientation. It writes an Enformer-compatible CSV plus metadata.

No Enformer inference is run here and source TCGA files are read-only inputs.
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
from dataclasses import dataclass, field
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Iterable

from pik3ca_background_qc import allele_key, allele_id, assert_unique_alleles


FOCAL_CHROM = "chr3"
FOCAL_POS = 179203524
FOCAL_REF = "G"
FOCAL_ALT = "C"
FOCAL_MUT_ID = "chr3:179203524:179203524:G:C:PIK3CA"
FOCAL_GENE = "PIK3CA"
FOCAL_ENSG = "ENSG00000121879"
FOCAL_TRANSCRIPT = "ENST00000263967"
FOCAL_TSS = 179148357
FOCAL_STRAND = 1
FOCAL_CONTEXT = "GGCTCGCCCCC"

ENFORMER_N_BINS = 896
ENFORMER_NT_PER_BIN = 128
ENFORMER_PREDICT_LEN = ENFORMER_N_BINS * ENFORMER_NT_PER_BIN
WINDOW_HALF_BINS = 2

BASES = {"A", "C", "G", "T"}
RC = str.maketrans("ACGTacgt", "TGCAtgca")


@dataclass
class TranscriptInfo:
    gene: str
    ensg: str
    chrom: str
    strand: int
    transcript_id: str
    transcript_v_id: str
    transcript_start: int
    transcript_end: int
    transcript_biotype: str
    tss_pos: int


@dataclass
class VariantAccumulator:
    row: dict[str, Any]
    source_path: str = ''
    projects: set[str] = field(default_factory=set)
    samples: set[str] = field(default_factory=set)
    classifications: set[str] = field(default_factory=set)
    consequences: set[str] = field(default_factory=set)
    filters: set[str] = field(default_factory=set)
    n_source_rows: int = 0
    n_valid_somatic_rows: int = 0

    def add_source(self, source_row: dict[str, str]) -> None:
        self.n_source_rows += 1
        project = source_row.get("Proj_name", "")
        sample = source_row.get("Tumor_Sample_Barcode", "")
        if project:
            self.projects.add(project)
        if sample:
            self.samples.add(sample)
        for key, target in [
            ("Variant_Classification", self.classifications),
            ("One_Consequence", self.consequences),
            ("GDC_FILTER", self.filters),
        ]:
            value = source_row.get(key, "")
            if value:
                target.add(value)
        if truthy(source_row.get("GDC_Valid_Somatic", "")):
            self.n_valid_somatic_rows += 1

    def finalize(self) -> dict[str, Any]:
        out = dict(self.row)
        out.update(
            {
                "n_source_rows": self.n_source_rows,
                "n_tcga_projects": len(self.projects),
                "tcga_projects": ";".join(sorted(self.projects)),
                "n_unique_samples": len(self.samples),
                "n_valid_somatic_rows": self.n_valid_somatic_rows,
                "variant_classifications": ";".join(sorted(self.classifications)),
                "consequences": ";".join(sorted(self.consequences)),
                "gdc_filters": ";".join(sorted(self.filters)),
            }
        )
        return out


class TranscriptIndex:
    def __init__(self, annotation_json_dir: Path):
        self.annotation_json_dir = annotation_json_dir
        self._gene_cache: dict[str, dict[str, TranscriptInfo]] = {}

    def get(self, gene: str, transcript_id: str) -> TranscriptInfo | None:
        gene = str(gene).strip()
        transcript_id = strip_version(transcript_id)
        if not gene or not transcript_id:
            return None
        if gene not in self._gene_cache:
            self._gene_cache[gene] = self._load_gene(gene)
        return self._gene_cache[gene].get(transcript_id)

    def _load_gene(self, gene: str) -> dict[str, TranscriptInfo]:
        path = self.annotation_json_dir / f"{gene}_annotation.json"
        if not path.exists():
            return {}
        try:
            data = json.loads(path.read_text())
        except json.JSONDecodeError:
            return {}
        chrom = norm_chrom(data.get("chrm", ""))
        strand = -1 if bool(data.get("rev", False)) else 1
        ensg = str(data.get("gene_ID", "")).strip()
        transcript_infos: dict[str, TranscriptInfo] = {}
        for tx in data.get("transcripts", []):
            tx_id = strip_version(tx.get("transcript_id", ""))
            if not tx_id:
                continue
            try:
                start = int(tx["transcript_start"])
                end = int(tx["transcript_end"])
            except (KeyError, TypeError, ValueError):
                continue
            # Frozen custom JSON uses transcript-oriented endpoints on minus.
            # Normalize bounds before choosing the biological 5-prime end.
            low, high = sorted((start, end))
            if low < 1:
                raise ValueError(f"Invalid transcript coordinates: {path} {tx_id}")
            tss = high if strand == -1 else low
            info = TranscriptInfo(
                gene=gene,
                ensg=ensg,
                chrom=chrom,
                strand=strand,
                transcript_id=tx_id,
                transcript_v_id=str(tx.get("transcript_v_id", "")).strip(),
                transcript_start=start,
                transcript_end=end,
                transcript_biotype=str(tx.get("transcript_biotype", "")).strip(),
                tss_pos=tss,
            )
            transcript_infos[tx_id] = info
            tx_v_id = strip_version(tx.get("transcript_v_id", ""))
            if tx_v_id:
                transcript_infos[tx_v_id] = info
        return transcript_infos


def strip_version(value: Any) -> str:
    return str(value).strip().split(".")[0]


def norm_chrom(value: Any) -> str:
    text = str(value).strip()
    return text if text.startswith("chr") else f"chr{text}"


def clean_base(value: Any) -> str:
    return str(value).strip().upper()


def truthy(value: Any) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def choose_alt(row: dict[str, str], ref: str) -> str:
    allele2 = clean_base(row.get("Tumor_Seq_Allele2", ""))
    allele1 = clean_base(row.get("Tumor_Seq_Allele1", ""))
    if allele2 in BASES and allele2 != ref:
        return allele2
    if allele1 in BASES and allele1 != ref:
        return allele1
    return allele2


def is_intronic(row: dict[str, str]) -> bool:
    text = " ".join(
        str(row.get(key, "")).lower()
        for key in ("Variant_Classification", "One_Consequence", "Consequence")
    )
    return "intron" in text or "intron_variant" in text


def pred_start_for_center(pos: int) -> int:
    return pos - (ENFORMER_PREDICT_LEN // 2) + 1


def tss_bin_for_center(pos: int, tss_pos: int) -> int:
    pred_start = pred_start_for_center(pos)
    return (tss_pos - pred_start) // ENFORMER_NT_PER_BIN


def tss_window_valid(pos: int, tss_pos: int) -> bool:
    tss_bin = tss_bin_for_center(pos, tss_pos)
    return WINDOW_HALF_BINS <= tss_bin < ENFORMER_N_BINS - WINDOW_HALF_BINS


def safe_int(value: Any) -> int | None:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def valid_context(value: Any) -> str:
    text = str(value).strip().upper()
    return text if text and set(text) <= BASES else ""


def gc_fraction(seq: str) -> float:
    if not seq:
        return math.nan
    return (seq.count("G") + seq.count("C")) / len(seq)


def centered_trinucleotide(seq: str) -> str:
    if len(seq) < 3:
        return ""
    center = len(seq) // 2
    return seq[center - 1 : center + 2]


def reverse_complement(seq: str) -> str:
    return seq.translate(RC)[::-1].upper()


def pyrimidine_normalized_context(ref: str, alt: str, context: str) -> tuple[str, str]:
    if ref in {"A", "G"}:
        ref = reverse_complement(ref)
        alt = reverse_complement(alt)
        context = reverse_complement(context) if context else ""
    return f"{ref}>{alt}", context


def signed_transcript_distance(pos: int, tss_pos: int, strand: int) -> int:
    return (pos - tss_pos) if strand == 1 else (tss_pos - pos)


def make_mut_id(chrom: str, pos: int, ref: str, alt: str, gene: str, transcript_id: str) -> str:
    if chrom == FOCAL_CHROM and pos == FOCAL_POS and ref == FOCAL_REF and alt == FOCAL_ALT and gene == FOCAL_GENE:
        return FOCAL_MUT_ID
    return f"{chrom}:{pos}:{pos}:{ref}:{alt}:{gene}:{transcript_id}"


def table_paths(args: argparse.Namespace) -> list[Path]:
    if args.mutation_table_glob:
        paths = [Path(p) for p in glob.glob(args.mutation_table_glob)]
    else:
        paths = sorted(args.allgenes_root.glob("*/GeneMutTble.txt"))
    if args.max_gene_tables and args.max_gene_tables > 0:
        paths = paths[: args.max_gene_tables]
    return sorted(paths)


def focal_reference_row() -> dict[str, Any]:
    focal_abs_distance = abs(FOCAL_POS - FOCAL_TSS)
    focal_signed_tx_distance = signed_transcript_distance(FOCAL_POS, FOCAL_TSS, FOCAL_STRAND)
    focal_context_class, focal_norm_context = pyrimidine_normalized_context(FOCAL_REF, FOCAL_ALT, FOCAL_CONTEXT)
    focal_tri = centered_trinucleotide(FOCAL_CONTEXT)
    focal_norm_tri = centered_trinucleotide(focal_norm_context)
    return {
        "mut_id": FOCAL_MUT_ID,
        "Chromosome": FOCAL_CHROM,
        "Start_Position": FOCAL_POS,
        "End_Position": FOCAL_POS,
        "ref_allele": FOCAL_REF,
        "mut_allele": FOCAL_ALT,
        "Gene": FOCAL_GENE,
        "ENSG": FOCAL_ENSG,
        "Strand": FOCAL_STRAND,
        "Variant_Type": "SNP",
        "Transcript stable ID": FOCAL_TRANSCRIPT,
        "source_pool": "focal",
        "is_focal": 1,
        "target_tss_chrom": FOCAL_CHROM,
        "target_tss_pos": FOCAL_TSS,
        "target_transcript_strand": FOCAL_STRAND,
        "target_transcript_start": FOCAL_TSS,
        "target_transcript_end": 179240093,
        "target_transcript_biotype": "protein_coding",
        "distance_to_tss_bp": FOCAL_POS - FOCAL_TSS,
        "signed_transcript_distance_to_tss_bp": focal_signed_tx_distance,
        "abs_distance_to_tss_bp": focal_abs_distance,
        "tss_bin_0based_if_centered": tss_bin_for_center(FOCAL_POS, FOCAL_TSS),
        "tss_window_valid": int(tss_window_valid(FOCAL_POS, FOCAL_TSS)),
        "tcga_context": FOCAL_CONTEXT,
        "context_length": len(FOCAL_CONTEXT),
        "context_gc_fraction": gc_fraction(FOCAL_CONTEXT),
        "tri_context": focal_tri,
        "pyrimidine_mutation_class": focal_context_class,
        "pyrimidine_tri_context": focal_norm_tri,
        "match_score": 0.0,
        "matched_null_rank": 0,
        "distance_abs_diff_bp": 0,
        "context_gc_abs_diff": 0.0,
        "same_pyrimidine_mutation_class": 1,
        "same_pyrimidine_tri_context": 1,
        "same_transcript_side": 1,
    }


def candidate_from_row(
    row: dict[str, str],
    tx_index: TranscriptIndex,
    args: argparse.Namespace,
) -> dict[str, Any] | None:
    if args.tcga_only and not str(row.get("Proj_name", "")).startswith("TCGA_"):
        return None
    if args.valid_somatic_only and not truthy(row.get("GDC_Valid_Somatic", "")):
        return None
    gene = str(row.get("Gene_name", "") or row.get("SYMBOL", "")).strip()
    if not gene:
        return None
    if gene in args.exclude_gene_set:
        return None
    if args.require_intronic and not is_intronic(row):
        return None
    variant_type = clean_base(row.get("Variant_Type", ""))
    variant_class = clean_base(row.get("VARIANT_CLASS", ""))
    if variant_type != "SNP" and variant_class != "SNV":
        return None
    chrom = norm_chrom(row.get("Chromosome", ""))
    pos = safe_int(row.get("Start_Position", ""))
    if pos is None:
        return None
    ref = clean_base(row.get("Reference_Allele", ""))
    alt = choose_alt(row, ref)
    if ref not in BASES or alt not in BASES or alt == ref:
        return None
    if args.require_ref and ref != args.require_ref:
        return None
    if args.require_alt and alt != args.require_alt:
        return None
    if chrom == FOCAL_CHROM and pos == FOCAL_POS and ref == FOCAL_REF and alt == FOCAL_ALT:
        return None
    transcript_id = strip_version(row.get("Transcript_ID", "") or row.get("Feature", ""))
    tx_info = tx_index.get(gene, transcript_id)
    if tx_info is None:
        return None
    if chrom != tx_info.chrom:
        return None
    if args.require_tss_window_valid and not tss_window_valid(pos, tx_info.tss_pos):
        return None

    distance = pos - tx_info.tss_pos
    abs_distance = abs(distance)
    signed_tx_distance = signed_transcript_distance(pos, tx_info.tss_pos, tx_info.strand)
    distance_abs_diff = abs(abs_distance - args.focal_abs_distance_bp)
    if args.max_abs_distance_delta_bp >= 0 and distance_abs_diff > args.max_abs_distance_delta_bp:
        return None

    context = valid_context(row.get("CONTEXT", ""))
    context_gc = gc_fraction(context)
    tri_context = centered_trinucleotide(context)
    pyr_class, pyr_context = pyrimidine_normalized_context(ref, alt, context)
    pyr_tri = centered_trinucleotide(pyr_context)
    if args.require_same_pyrimidine_mutation_class and pyr_class != args.focal_pyrimidine_mutation_class:
        return None

    mut_id = make_mut_id(chrom, pos, ref, alt, gene, tx_info.transcript_id)
    same_mut_class = int(pyr_class == args.focal_pyrimidine_mutation_class)
    same_tri = int(bool(pyr_tri) and pyr_tri == args.focal_pyrimidine_tri_context)
    same_side = int((signed_tx_distance >= 0) == (args.focal_signed_transcript_distance_bp >= 0))
    gc_diff = abs(context_gc - args.focal_context_gc_fraction) if math.isfinite(context_gc) else math.nan
    baseline_activity = args.baseline_activity_by_mut_id.get(mut_id, math.nan)
    baseline_diff = (
        abs(baseline_activity - args.focal_baseline_activity)
        if math.isfinite(baseline_activity) and math.isfinite(args.focal_baseline_activity)
        else math.nan
    )
    score = (
        args.distance_weight * (distance_abs_diff / max(1.0, args.distance_scale_bp))
        + args.mutation_class_weight * (1 - same_mut_class)
        + args.tri_context_weight * (1 - same_tri)
        + args.transcript_side_weight * (1 - same_side)
    )
    if math.isfinite(gc_diff):
        score += args.gc_weight * (gc_diff / max(1e-9, args.gc_scale))
    else:
        score += args.missing_context_penalty
    if args.baseline_activity_weight > 0:
        if math.isfinite(baseline_diff):
            score += args.baseline_activity_weight * (baseline_diff / max(1e-9, args.baseline_activity_scale))
        else:
            score += args.missing_baseline_activity_penalty

    return {
        "mut_id": mut_id,
        "Chromosome": chrom,
        "Start_Position": pos,
        "End_Position": pos,
        "ref_allele": ref,
        "mut_allele": alt,
        "Gene": gene,
        "ENSG": tx_info.ensg,
        "Strand": tx_info.strand,
        "Variant_Type": "SNP",
        "Transcript stable ID": tx_info.transcript_id,
        "source_pool": args.null_source_pool,
        "is_focal": 0,
        "target_tss_chrom": tx_info.chrom,
        "target_tss_pos": tx_info.tss_pos,
        "target_transcript_strand": tx_info.strand,
        "target_transcript_start": tx_info.transcript_start,
        "target_transcript_end": tx_info.transcript_end,
        "target_transcript_biotype": tx_info.transcript_biotype,
        "distance_to_tss_bp": distance,
        "signed_transcript_distance_to_tss_bp": signed_tx_distance,
        "abs_distance_to_tss_bp": abs_distance,
        "tss_bin_0based_if_centered": tss_bin_for_center(pos, tx_info.tss_pos),
        "tss_window_valid": int(tss_window_valid(pos, tx_info.tss_pos)),
        "tcga_context": context,
        "context_length": len(context),
        "context_gc_fraction": context_gc,
        "tri_context": tri_context,
        "pyrimidine_mutation_class": pyr_class,
        "pyrimidine_tri_context": pyr_tri,
        "match_score": score,
        "distance_abs_diff_bp": distance_abs_diff,
        "context_gc_abs_diff": gc_diff,
        "baseline_activity": baseline_activity,
        "baseline_activity_abs_diff": baseline_diff,
        "same_pyrimidine_mutation_class": same_mut_class,
        "same_pyrimidine_tri_context": same_tri,
        "same_transcript_side": same_side,
    }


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


def iter_rows(path: Path) -> Iterable[dict[str, str]]:
    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        yield from csv.DictReader(handle)


def add_source_summary_if_focal(focal: dict[str, Any], allgenes_root: Path) -> dict[str, Any]:
    path = allgenes_root / FOCAL_GENE / "GeneMutTble.txt"
    acc = VariantAccumulator(dict(focal))
    if path.exists():
        for row in iter_rows(path):
            pos = safe_int(row.get("Start_Position", ""))
            ref = clean_base(row.get("Reference_Allele", ""))
            alt = choose_alt(row, ref)
            if norm_chrom(row.get("Chromosome", "")) == FOCAL_CHROM and pos == FOCAL_POS and ref == FOCAL_REF and alt == FOCAL_ALT:
                acc.add_source(row)
    return acc.finalize()


def selected_rows(accumulators: dict[tuple[Any, ...], VariantAccumulator], max_null_variants: int) -> list[dict[str, Any]]:
    rows = [acc.finalize() for acc in accumulators.values()]
    rows.sort(
        key=lambda row: (
            float(row["match_score"]),
            int(row["distance_abs_diff_bp"]),
            safe_sort_float(row["context_gc_abs_diff"]),
            -int(row["same_pyrimidine_mutation_class"]),
            -int(row["same_pyrimidine_tri_context"]),
            str(row["Gene"]),
            str(row["mut_id"]),
        )
    )
    # Select one transcript per genomic allele before truncating the ranking.
    # Repeated samples, transcript IDs and overlapping genes are not new alleles.
    unique = {}
    alternatives = {}
    for row in rows:
        key = allele_key(row)
        unique.setdefault(key, row)
        alternatives.setdefault(key, set()).add((row['Gene'], row['Transcript stable ID']))
    rows = list(unique.values())
    for row in rows:
        key = allele_key(row)
        row['allele_id'] = allele_id(row)
        row['eligible_gene_transcript_annotations'] = ';'.join(':'.join(x) for x in sorted(alternatives[key]))
        row['n_eligible_gene_transcript_annotations'] = len(alternatives[key])
    if max_null_variants and max_null_variants > 0:
        rows = rows[:max_null_variants]
    for idx, row in enumerate(rows, start=1):
        row["matched_null_rank"] = idx
    return rows


def focal_gene_alleles(root: Path) -> set[tuple]:
    """Gene membership is independent of target-transcript eligibility."""
    path = root / FOCAL_GENE / 'GeneMutTble.txt'
    if not path.is_file():
        raise FileNotFoundError(f"Cannot establish PIK3CA membership: {path}")
    keys = set()
    for row in iter_rows(path):
        pos = safe_int(row.get('Start_Position'))
        ref = clean_base(row.get('Reference_Allele', ''))
        alt = choose_alt(row, ref)
        if pos and ref in BASES and alt in BASES and ref != alt:
            keys.add(allele_key({'Chromosome': row.get('Chromosome', ''),
                                 'Start_Position': pos, 'ref_allele': ref, 'mut_allele': alt}))
    return keys


def scan_tables(task):
    """Independent read-only scans; parent performs global allele ranking."""
    paths, args, pik3ca_keys = task
    index = TranscriptIndex(args.annotation_json_dir)
    accumulators = {}
    n_source = n_candidate = n_missing = 0
    for path in paths:
        for source in iter_rows(path):
            n_source += 1
            candidate = candidate_from_row(source, index, args)
            if candidate is None:
                n_missing += int(not (source.get('Transcript_ID') or source.get('Feature')))
                continue
            candidate['associated_with_PIK3CA'] = int(allele_key(candidate) in pik3ca_keys)
            if FOCAL_GENE in args.exclude_gene_set and candidate['associated_with_PIK3CA']:
                continue
            n_candidate += 1
            key = (*allele_key(candidate), candidate['Gene'], candidate['Transcript stable ID'])
            if key not in accumulators:
                accumulators[key] = VariantAccumulator(candidate, source_path=str(path))
            accumulators[key].add_source(source)
    return accumulators, n_source, n_candidate, n_missing


def combine_scans(results):
    combined = {}
    counts = [0, 0, 0]
    for accumulators, *numbers in results:
        counts = [a+b for a,b in zip(counts,numbers)]
        for key, acc in accumulators.items():
            if key not in combined:
                combined[key] = acc
                continue
            old = combined[key]
            if acc.source_path < old.source_path:
                old.row = acc.row
                old.source_path = acc.source_path
            for name in ('projects','samples','classifications','consequences','filters'):
                getattr(old,name).update(getattr(acc,name))
            old.n_source_rows += acc.n_source_rows
            old.n_valid_somatic_rows += acc.n_valid_somatic_rows
    return combined, *counts


def safe_sort_float(value: Any) -> float:
    try:
        out = float(value)
    except (TypeError, ValueError):
        return float("inf")
    return out if math.isfinite(out) else float("inf")


def load_baseline_activity(args: argparse.Namespace) -> dict[str, float]:
    if not args.baseline_activity_csv:
        return {}
    path = Path(args.baseline_activity_csv)
    values: dict[str, float] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if args.baseline_mut_id_column not in (reader.fieldnames or []):
            raise ValueError(f"Missing baseline mut-id column: {args.baseline_mut_id_column}")
        if args.baseline_activity_column not in (reader.fieldnames or []):
            raise ValueError(f"Missing baseline activity column: {args.baseline_activity_column}")
        for row in reader:
            mut_id = row.get(args.baseline_mut_id_column, "")
            try:
                value = float(row.get(args.baseline_activity_column, ""))
            except (TypeError, ValueError):
                continue
            if mut_id and math.isfinite(value):
                values[mut_id] = value
    return values


def write_candidate_summary(path: Path, rows: list[dict[str, Any]], selected: list[dict[str, Any]]) -> None:
    def finite_values(values: Iterable[Any]) -> list[float]:
        out = []
        for value in values:
            try:
                f = float(value)
            except (TypeError, ValueError):
                continue
            if math.isfinite(f):
                out.append(f)
        return out

    selected_scores = finite_values(row.get("match_score") for row in selected)
    selected_dist_diffs = finite_values(row.get("distance_abs_diff_bp") for row in selected)
    selected_gc_diffs = finite_values(row.get("context_gc_abs_diff") for row in selected)
    selected_baseline_diffs = finite_values(row.get("baseline_activity_abs_diff") for row in selected)
    summary = {
        "n_candidate_nulls_after_filters": len(rows),
        "n_selected_nulls": len(selected),
        "n_selected_unique_genes": len({row["Gene"] for row in selected}),
        "n_selected_same_pyrimidine_mutation_class": sum(int(row["same_pyrimidine_mutation_class"]) for row in selected),
        "n_selected_same_pyrimidine_tri_context": sum(int(row["same_pyrimidine_tri_context"]) for row in selected),
        "selected_match_score_min": min(selected_scores) if selected_scores else math.nan,
        "selected_match_score_max": max(selected_scores) if selected_scores else math.nan,
        "selected_distance_abs_diff_bp_min": min(selected_dist_diffs) if selected_dist_diffs else math.nan,
        "selected_distance_abs_diff_bp_max": max(selected_dist_diffs) if selected_dist_diffs else math.nan,
        "selected_gc_abs_diff_min": min(selected_gc_diffs) if selected_gc_diffs else math.nan,
        "selected_gc_abs_diff_max": max(selected_gc_diffs) if selected_gc_diffs else math.nan,
        "selected_baseline_activity_abs_diff_min": min(selected_baseline_diffs) if selected_baseline_diffs else math.nan,
        "selected_baseline_activity_abs_diff_max": max(selected_baseline_diffs) if selected_baseline_diffs else math.nan,
    }
    write_csv(path, [summary])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--allgenes_root",
        type=Path,
        required=True,
        help="Directory containing one <gene>/GeneMutTble.txt file per gene.",
    )
    parser.add_argument("--mutation_table_glob", default="")
    parser.add_argument(
        "--annotation_json_dir",
        type=Path,
        required=True,
        help="Directory containing Ensembl v107 <gene>_annotation.json files.",
    )
    parser.add_argument("--out_dir", required=True, type=Path)
    parser.add_argument("--max_gene_tables", type=int, default=0, help="Debug limit; 0 scans all tables.")
    parser.add_argument('--workers', type=int, default=1, help='Concurrent read-only source-table readers; global ranking is unchanged.')
    parser.add_argument("--max_null_variants", type=int, default=1000, help="Top matched nulls to write; 0 writes all filtered candidates.")
    parser.add_argument("--allow_non_tcga", action="store_true")
    parser.add_argument("--valid_somatic_only", action="store_true")
    parser.add_argument("--allow_non_intronic", action="store_true")
    parser.add_argument("--allow_tss_window_invalid", action="store_true")
    parser.add_argument("--include_focal_gene_null_candidates", action="store_true", default=True, help="Include nonfocal PIK3CA variants, as in the reported background (always enabled).")
    parser.add_argument("--require_same_pyrimidine_mutation_class", action="store_true")
    parser.add_argument("--require_ref", default="", help="Optional raw genomic reference allele filter, e.g. G.")
    parser.add_argument("--require_alt", default="", help="Optional raw genomic alternate allele filter, e.g. C.")
    parser.add_argument("--null_source_pool", default="tcga_matched_context_snv")
    parser.add_argument("--max_abs_distance_delta_bp", type=int, default=10000)
    parser.add_argument("--distance_scale_bp", type=float, default=5000.0)
    parser.add_argument("--gc_scale", type=float, default=0.10)
    parser.add_argument("--distance_weight", type=float, default=1.0)
    parser.add_argument("--gc_weight", type=float, default=1.0)
    parser.add_argument("--mutation_class_weight", type=float, default=0.5)
    parser.add_argument("--tri_context_weight", type=float, default=0.25)
    parser.add_argument("--transcript_side_weight", type=float, default=0.25)
    parser.add_argument("--missing_context_penalty", type=float, default=1.0)
    parser.add_argument("--baseline_activity_csv", default="", help="Optional precomputed baseline-activity table keyed by mut_id.")
    parser.add_argument("--baseline_mut_id_column", default="mut_id")
    parser.add_argument("--baseline_activity_column", default="baseline_activity")
    parser.add_argument("--focal_baseline_activity", type=float, default=math.nan)
    parser.add_argument("--baseline_activity_weight", type=float, default=0.0)
    parser.add_argument("--baseline_activity_scale", type=float, default=1.0)
    parser.add_argument("--missing_baseline_activity_penalty", type=float, default=1.0)
    args = parser.parse_args()

    if not args.allgenes_root.is_dir():
        parser.error(f"--allgenes_root is not a directory: {args.allgenes_root}")
    if not args.annotation_json_dir.is_dir():
        parser.error(f"--annotation_json_dir is not a directory: {args.annotation_json_dir}")

    args.tcga_only = not args.allow_non_tcga
    args.require_intronic = not args.allow_non_intronic
    args.require_tss_window_valid = not args.allow_tss_window_invalid
    args.exclude_gene_set = set()  # The exact focal allele is excluded separately.
    args.require_ref = clean_base(args.require_ref)
    args.require_alt = clean_base(args.require_alt)
    if args.require_ref and args.require_ref not in BASES:
        raise ValueError(f"--require_ref must be one of {sorted(BASES)}; got {args.require_ref!r}")
    if args.require_alt and args.require_alt not in BASES:
        raise ValueError(f"--require_alt must be one of {sorted(BASES)}; got {args.require_alt!r}")
    args.baseline_activity_by_mut_id = load_baseline_activity(args)

    focal = focal_reference_row()
    focal["baseline_activity"] = args.focal_baseline_activity
    focal["baseline_activity_abs_diff"] = 0.0 if math.isfinite(args.focal_baseline_activity) else math.nan
    args.focal_abs_distance_bp = int(focal["abs_distance_to_tss_bp"])
    args.focal_signed_transcript_distance_bp = int(focal["signed_transcript_distance_to_tss_bp"])
    args.focal_context_gc_fraction = float(focal["context_gc_fraction"])
    args.focal_pyrimidine_mutation_class = str(focal["pyrimidine_mutation_class"])
    args.focal_pyrimidine_tri_context = str(focal["pyrimidine_tri_context"])

    args.out_dir.mkdir(parents=True, exist_ok=True)
    paths = table_paths(args)
    if not paths:
        parser.error("No GeneMutTble.txt inputs were found")
    pik3ca_keys = focal_gene_alleles(args.allgenes_root)
    if args.workers < 1:
        parser.error('--workers must be positive')
    if args.workers == 1:
        accumulators, n_source_rows, n_candidate_rows, n_missing_transcript = scan_tables((paths,args,pik3ca_keys))
    else:
        tasks = [(paths[i::args.workers],args,pik3ca_keys) for i in range(args.workers)]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            accumulators, n_source_rows, n_candidate_rows, n_missing_transcript = combine_scans(pool.map(scan_tables,tasks))

    all_null_rows = [acc.finalize() for acc in accumulators.values()]
    null_rows = selected_rows(accumulators, args.max_null_variants)
    focal_row = add_source_summary_if_focal(focal, args.allgenes_root)
    rows = [focal_row] + null_rows
    assert_unique_alleles(rows)
    write_csv(args.out_dir / 'eligible_transcript_annotations.csv', all_null_rows)

    metadata_path = args.out_dir / "tier2_pik3ca_matched_context_variants_with_metadata.csv"
    enformer_path = args.out_dir / "tier2_pik3ca_matched_context_variants_for_enformer.csv"
    summary_csv_path = args.out_dir / "tier2_pik3ca_matched_context_candidate_summary.csv"
    write_csv(metadata_path, rows)
    enformer_cols = [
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
        "source_pool",
        "is_focal",
        "target_tss_chrom",
        "target_tss_pos",
        "target_transcript_strand",
        "distance_to_tss_bp",
        "signed_transcript_distance_to_tss_bp",
        "abs_distance_to_tss_bp",
        "tss_bin_0based_if_centered",
        "tss_window_valid",
        "match_score",
        "matched_null_rank",
        "allele_id",
        "associated_with_PIK3CA",
        "distance_abs_diff_bp",
        "context_gc_abs_diff",
        "baseline_activity",
        "baseline_activity_abs_diff",
        "same_pyrimidine_mutation_class",
        "same_pyrimidine_tri_context",
        "same_transcript_side",
    ]
    write_csv(enformer_path, [{key: row.get(key, "") for key in enformer_cols} for row in rows])
    write_candidate_summary(summary_csv_path, all_null_rows, null_rows)

    summary = {
        "allgenes_root": str(args.allgenes_root),
        "mutation_table_glob": args.mutation_table_glob,
        "annotation_json_dir": str(args.annotation_json_dir),
        "n_gene_tables_scanned": len(paths),
        "source_reader_workers": args.workers,
        "n_source_rows_read": n_source_rows,
        "n_candidate_rows_before_dedup": n_candidate_rows,
        "n_candidate_gene_transcript_records": len(accumulators),
        "n_unique_candidate_nulls_after_filters": len({allele_key(x) for x in all_null_rows}),
        "tss_convention": "genomic_low_on_plus_high_on_minus",
        "uniqueness_unit": "GRCh38/chromosome/1-based-position/REF/ALT",
        "n_selected_nulls": len(null_rows),
        "n_variants_total_including_focal": len(rows),
        "n_rows_without_transcript_field_seen": n_missing_transcript,
        "tcga_only": args.tcga_only,
        "valid_somatic_only": args.valid_somatic_only,
        "require_intronic": args.require_intronic,
        "require_tss_window_valid": args.require_tss_window_valid,
        "exclude_focal_gene": FOCAL_GENE in args.exclude_gene_set,
        "require_ref": args.require_ref,
        "require_alt": args.require_alt,
        "null_source_pool": args.null_source_pool,
        "max_abs_distance_delta_bp": args.max_abs_distance_delta_bp,
        "max_null_variants": args.max_null_variants,
        "focal": focal,
        "matching_weights": {
            "distance_scale_bp": args.distance_scale_bp,
            "gc_scale": args.gc_scale,
            "distance_weight": args.distance_weight,
            "gc_weight": args.gc_weight,
            "mutation_class_weight": args.mutation_class_weight,
            "tri_context_weight": args.tri_context_weight,
            "transcript_side_weight": args.transcript_side_weight,
            "missing_context_penalty": args.missing_context_penalty,
            "baseline_activity_csv": args.baseline_activity_csv,
            "baseline_activity_column": args.baseline_activity_column,
            "focal_baseline_activity": args.focal_baseline_activity,
            "baseline_activity_weight": args.baseline_activity_weight,
            "baseline_activity_scale": args.baseline_activity_scale,
            "missing_baseline_activity_penalty": args.missing_baseline_activity_penalty,
        },
        "outputs": {
            "metadata_csv": str(metadata_path),
            "enformer_csv": str(enformer_path),
            "candidate_summary_csv": str(summary_csv_path),
        },
    }
    (args.out_dir / "prepare_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
