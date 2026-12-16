#!/usr/bin/env python3
"""Extract TCGA carrier fractions for the focal PIK3CA mutation.

Numerator: 2021 PIK3CA GeneMutTble focal chr3:179203524 G>C calls.
Denominator: unique patients per TCGA cohort from 2018 project FullMutTble.txt files.
"""

from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


FOCAL_CHROM = "chr3"
FOCAL_POS = 179_203_524
FOCAL_REF = "G"
FOCAL_ALT = "C"


def patient_from_barcode(barcode: str) -> str:
    barcode = (barcode or "").strip()
    if len(barcode) >= 12 and barcode.startswith("TCGA-"):
        return barcode[:12]
    return barcode


def project_code(proj_name: str) -> str:
    s = (proj_name or "").strip()
    if s.startswith("TCGA_"):
        return s.split("TCGA_", 1)[1]
    if s.startswith("TCGA-"):
        return s.split("TCGA-", 1)[1]
    return s


def is_focal_row(row: dict[str, str]) -> bool:
    try:
        chrom = row.get("Chromosome", "").strip()
        start = int(float(row.get("Start_Position", "")))
        end = int(float(row.get("End_Position", "")))
    except Exception:
        return False
    if chrom != FOCAL_CHROM or start != FOCAL_POS or end != FOCAL_POS:
        return False
    if row.get("Reference_Allele", "").strip().upper() != FOCAL_REF:
        return False
    alleles = {
        row.get("Tumor_Seq_Allele1", "").strip().upper(),
        row.get("Tumor_Seq_Allele2", "").strip().upper(),
        row.get("Allele", "").strip().upper(),
    }
    return FOCAL_ALT in alleles


def read_focal_carriers(pik3ca_table: Path) -> tuple[list[dict[str, str]], dict[str, set[str]]]:
    rows_out: list[dict[str, str]] = []
    carriers: dict[str, set[str]] = {}
    with pik3ca_table.open(newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if not is_focal_row(row):
                continue
            proj = project_code(row.get("Proj_name", ""))
            patient = patient_from_barcode(row.get("Tumor_Sample_Barcode", ""))
            if not proj or not patient:
                continue
            carriers.setdefault(proj, set()).add(patient)
            rows_out.append(
                {
                    "project": proj,
                    "patient_id": patient,
                    "tumor_sample_barcode": row.get("Tumor_Sample_Barcode", ""),
                    "chromosome": row.get("Chromosome", ""),
                    "start_position": row.get("Start_Position", ""),
                    "end_position": row.get("End_Position", ""),
                    "reference_allele": row.get("Reference_Allele", ""),
                    "tumor_seq_allele1": row.get("Tumor_Seq_Allele1", ""),
                    "tumor_seq_allele2": row.get("Tumor_Seq_Allele2", ""),
                    "allele": row.get("Allele", ""),
                    "variant_classification": row.get("Variant_Classification", ""),
                    "variant_type": row.get("Variant_Type", ""),
                    "gdc_filter": row.get("GDC_FILTER", ""),
                    "gdc_valid_somatic": row.get("GDC_Valid_Somatic", ""),
                    "filter": row.get("FILTER", ""),
                    "callers": row.get("callers", ""),
                }
            )
    return rows_out, carriers


def read_denominator_file(path: Path) -> tuple[str, int, str]:
    project = path.parent.name
    patients: set[str] = set()
    status = "ok"
    try:
        with path.open(newline="") as f:
            reader = csv.DictReader(f)
            if "Tumor_Sample_Barcode" not in (reader.fieldnames or []):
                return project, 0, "missing Tumor_Sample_Barcode"
            for row in reader:
                patient = patient_from_barcode(row.get("Tumor_Sample_Barcode", ""))
                if patient:
                    patients.add(patient)
    except Exception as exc:
        status = f"error: {exc}"
    return project, len(patients), status


def read_denominators(denom_root: Path, workers: int) -> list[dict[str, str]]:
    files = sorted(denom_root.glob("*/FullMutTble.txt"))
    rows: list[dict[str, str]] = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(read_denominator_file, p): p for p in files}
        for fut in as_completed(futures):
            project, n, status = fut.result()
            rows.append(
                {
                    "project": project,
                    "denominator_patients": str(n),
                    "denominator_source_file": str(futures[fut]),
                    "status": status,
                }
            )
    return sorted(rows, key=lambda r: r["project"])


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--pik3ca_table",
        type=Path,
        required=True,
        help="PIK3CA GeneMutTble.txt containing the focal mutation calls.",
    )
    ap.add_argument(
        "--denom_root",
        type=Path,
        required=True,
        help="Directory containing one <TCGA cohort>/FullMutTble.txt file per cohort.",
    )
    ap.add_argument("--out_dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    if not args.pik3ca_table.is_file():
        ap.error(f"--pik3ca_table is not a file: {args.pik3ca_table}")
    if not args.denom_root.is_dir():
        ap.error(f"--denom_root is not a directory: {args.denom_root}")
    if args.workers < 1:
        ap.error("--workers must be at least 1")

    args.out_dir.mkdir(parents=True, exist_ok=True)

    focal_rows, carriers = read_focal_carriers(args.pik3ca_table)
    denom_rows = read_denominators(args.denom_root, args.workers)
    denom_by_project = {r["project"]: int(r["denominator_patients"]) for r in denom_rows}

    summary_rows: list[dict[str, str]] = []
    for project, patients in sorted(carriers.items()):
        denominator = denom_by_project.get(project, 0)
        carrier_n = len(patients)
        fraction = carrier_n / denominator if denominator else 0.0
        summary_rows.append(
            {
                "project": project,
                "carrier_patients": str(carrier_n),
                "denominator_patients": str(denominator),
                "carrier_fraction": f"{fraction:.8f}",
                "carrier_percent": f"{100 * fraction:.4f}",
                "carrier_patient_ids": ";".join(sorted(patients)),
                "numerator_source": str(args.pik3ca_table),
                "denominator_source": str(args.denom_root),
            }
        )
    summary_rows.sort(key=lambda r: (float(r["carrier_fraction"]), int(r["carrier_patients"])), reverse=True)

    write_tsv(
        args.out_dir / "tcga_pik3ca_focal_mutation_carrier_rows.tsv",
        focal_rows,
        [
            "project",
            "patient_id",
            "tumor_sample_barcode",
            "chromosome",
            "start_position",
            "end_position",
            "reference_allele",
            "tumor_seq_allele1",
            "tumor_seq_allele2",
            "allele",
            "variant_classification",
            "variant_type",
            "gdc_filter",
            "gdc_valid_somatic",
            "filter",
            "callers",
        ],
    )
    write_tsv(
        args.out_dir / "tcga_project_denominators_2018_full_mut_table.tsv",
        denom_rows,
        ["project", "denominator_patients", "denominator_source_file", "status"],
    )
    write_tsv(
        args.out_dir / "tcga_pik3ca_focal_mutation_carrier_fraction.tsv",
        summary_rows,
        [
            "project",
            "carrier_patients",
            "denominator_patients",
            "carrier_fraction",
            "carrier_percent",
            "carrier_patient_ids",
            "numerator_source",
            "denominator_source",
        ],
    )

    with (args.out_dir / "summary.txt").open("w") as f:
        f.write(f"focal_rows={len(focal_rows)}\n")
        f.write(f"carrier_projects={len(summary_rows)}\n")
        f.write(f"denominator_projects={len(denom_rows)}\n")
        f.write(f"workers={args.workers}\n")


if __name__ == "__main__":
    main()
