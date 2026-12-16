#!/usr/bin/env python3
"""Create medoid-only tissue-agnostic track group files for PIK3CA Tier-2 runs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


ROOT = Path("outputs/single_variant_runs/pik3ca_tcga_20260421")
DEFAULT_CAGE = ROOT / "cage_analysis_package_medoids_tau0.85_complete" / "tracks_with_analysis_categories.csv"
DEFAULT_NONCAGE = ROOT / "noncage_support_medoids_tau0.85_complete" / "all_noncage_tracks.csv"
DEFAULT_OUT = ROOT / "tissue_agnostic_medoid_groups_20260703"

FAMILIES = {
    "promoter_histone": "all_promoter_histone_medoids",
    "enhancer_histone": "all_enhancer_histone_medoids",
    "ctcf_cohesin": "all_ctcf_medoids",
    "pol2": "all_pol2_medoids",
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cage_tracks", type=Path, required=True)
    parser.add_argument("--noncage_tracks", type=Path, required=True)
    parser.add_argument("--out_dir", type=Path, required=True)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    cage = pd.read_csv(args.cage_tracks)
    cage_out = cage.copy()
    cage_out["analysis_category_original"] = cage_out["analysis_category"]
    cage_out["analysis_category"] = "all_cage_medoids"
    cage_out.to_csv(args.out_dir / "cage_tracks_tissue_agnostic_medoids.csv", index=False)

    noncage = pd.read_csv(args.noncage_tracks)
    keep = noncage[noncage["mechanistic_family"].isin(FAMILIES)].copy()
    is_ctcf = keep["mechanistic_family"].eq("ctcf_cohesin")
    keep = keep[(~is_ctcf) | keep["target"].astype(str).str.upper().eq("CTCF")].copy()
    keep["analysis_category_original"] = keep["analysis_category"]
    keep["analysis_category"] = keep["mechanistic_family"].map(FAMILIES)
    keep.to_csv(args.out_dir / "noncage_tracks_tissue_agnostic_medoids.csv", index=False)

    summary_rows = [
        {
            "source": "cage",
            "family": "cage",
            "analysis_category": "all_cage_medoids",
            "n_tracks": int(cage_out.shape[0]),
            "n_cancer_tracks": int(cage_out["Cancer"].astype(bool).sum()),
        }
    ]
    for family, category in FAMILIES.items():
        sub = keep[keep["mechanistic_family"].eq(family)]
        summary_rows.append(
            {
                "source": "noncage",
                "family": "ctcf_only" if family == "ctcf_cohesin" else family,
                "analysis_category": category,
                "n_tracks": int(sub.shape[0]),
                "n_cancer_tracks": int(sub["Cancer"].astype(bool).sum()),
            }
        )
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(args.out_dir / "track_group_summary.tsv", sep="\t", index=False)
    manifest = {
        "source_note": "Medoid-only global/tissue-agnostic track groups for PIK3CA compact Tier-2 reruns.",
        "cage_input": str(args.cage_tracks),
        "noncage_input": str(args.noncage_tracks),
        "outputs": {
            "cage_tracks_csv": str(args.out_dir / "cage_tracks_tissue_agnostic_medoids.csv"),
            "noncage_tracks_csv": str(args.out_dir / "noncage_tracks_tissue_agnostic_medoids.csv"),
            "track_group_summary_tsv": str(args.out_dir / "track_group_summary.tsv"),
        },
        "track_groups": summary_rows,
    }
    (args.out_dir / "summary.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
