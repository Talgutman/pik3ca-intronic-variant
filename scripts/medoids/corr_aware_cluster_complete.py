#!/usr/bin/env python3
"""Complete-linkage clustering within single-linkage components, with QC metrics."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Complete-linkage clustering within components")
    p.add_argument("--corr", required=True, help="Path to correlation .npy")
    p.add_argument("--tau", type=float, required=True, help="Correlation threshold")
    p.add_argument("--single-clusters", required=True, help="Path to single-linkage clusters.json")
    p.add_argument("--feature-names", required=True, help="Path to enformer_feature_names.txt")
    p.add_argument("--feature-metadata", required=True, help="Path to feature_metadata.csv")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--label", required=True, help="Label for outputs")
    p.add_argument("--use-abs", action="store_true", help="Use abs(corr)")
    return p.parse_args()


def medoid_from_abs(abs_corr: np.ndarray, members: list[int]) -> int:
    if len(members) == 1:
        return members[0]
    sub = abs_corr[np.ix_(members, members)]
    dist = 1.0 - sub
    mean_dist = dist.mean(axis=1)
    return members[int(mean_dist.argmin())]


def cluster_qc(abs_corr: np.ndarray, members: list[int], medoid: int) -> dict:
    if len(members) == 1:
        return {
            "min_abs_corr": 1.0,
            "p10_abs_corr": 1.0,
            "median_abs_corr": 1.0,
            "diameter": 0.0,
            "medoid_min_abs_corr": 1.0,
            "medoid_median_abs_corr": 1.0,
        }
    sub = abs_corr[np.ix_(members, members)]
    tri = np.triu_indices(len(members), k=1)
    vals = sub[tri]
    dist = 1.0 - sub
    diam = float(dist.max())
    medoid_idx = members.index(medoid)
    medoid_corr = sub[medoid_idx, :]
    return {
        "min_abs_corr": float(vals.min()),
        "p10_abs_corr": float(np.percentile(vals, 10)),
        "median_abs_corr": float(np.median(vals)),
        "diameter": diam,
        "medoid_min_abs_corr": float(np.min(medoid_corr[medoid_corr < 1.0])) if len(members) > 1 else 1.0,
        "medoid_median_abs_corr": float(np.median(medoid_corr[medoid_corr < 1.0])) if len(members) > 1 else 1.0,
    }


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    corr = np.load(args.corr, mmap_mode="r")
    if corr.ndim != 2 or corr.shape[0] != corr.shape[1]:
        raise ValueError(f"Correlation matrix must be square, got {corr.shape}")
    abs_corr = np.abs(corr) if args.use_abs else corr

    names = [ln.strip() for ln in Path(args.feature_names).read_text().splitlines() if ln.strip()]
    feat_meta = pd.read_csv(args.feature_metadata).set_index("track_idx")

    single = json.loads(Path(args.single_clusters).read_text())
    components = [c["members"] for c in single["clusters"]]

    clusters = []
    qc_rows = []
    table_rows = []

    cluster_id = 0
    for comp in components:
        comp = list(comp)
        if len(comp) == 1:
            members_list = [comp]
        else:
            sub = abs_corr[np.ix_(comp, comp)]
            dist = 1.0 - sub
            condensed = squareform(dist, checks=False)
            Z = linkage(condensed, method="complete")
            labels = fcluster(Z, t=(1.0 - args.tau), criterion="distance")
            members_list = []
            for lab in np.unique(labels):
                members = [comp[i] for i in np.where(labels == lab)[0]]
                members_list.append(members)

        for members in members_list:
            members = sorted(members)
            medoid = medoid_from_abs(abs_corr, members)
            clusters.append({
                "cluster_id": int(cluster_id),
                "members": [int(x) for x in members],
                "size": int(len(members)),
                "medoid": int(medoid),
            })

            qc = cluster_qc(abs_corr, members, medoid)
            qc_rows.append({
                "cluster_id": int(cluster_id),
                "size": int(len(members)),
                **qc,
            })

            table_rows.append({
                "cluster_id": int(cluster_id),
                "size": int(len(members)),
                "medoid": int(medoid),
                "medoid_name": names[medoid] if medoid < len(names) else "",
                "medoid_tissue": feat_meta.loc[medoid, "tissue"],
                "medoid_assay": feat_meta.loc[medoid, "assay_group"],
                "medoid_cancer": feat_meta.loc[medoid, "Cancer"],
                "medoid_fetus": feat_meta.loc[medoid, "Fetus"],
            })

            cluster_id += 1

    meta = {
        "label": args.label,
        "corr_path": args.corr,
        "tau": args.tau,
        "use_abs": bool(args.use_abs),
        "n_tracks": int(corr.shape[0]),
        "n_clusters": int(len(clusters)),
    }

    (outdir / "clusters.json").write_text(json.dumps({"meta": meta, "clusters": clusters}))
    pd.DataFrame(qc_rows).to_csv(outdir / "cluster_qc.csv", index=False)
    pd.DataFrame(table_rows).to_csv(outdir / "cluster_table.csv", index=False)

    # Summary
    sizes = [c["size"] for c in clusters]
    summary = {
        **meta,
        "cluster_size_mean": float(np.mean(sizes)),
        "cluster_size_median": float(np.median(sizes)),
        "cluster_size_max": int(np.max(sizes)),
        "clusters_gt1": int(sum(1 for s in sizes if s > 1)),
    }
    (outdir / "summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
