#!/usr/bin/env python3
"""Cluster tracks by high absolute correlation and select medoids."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Cluster tracks by correlation")
    p.add_argument("--corr", required=True, help="Path to correlation .npy (square matrix)")
    p.add_argument("--threshold", type=float, required=True, help="abs(corr) threshold for edges")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--use-abs", action="store_true", help="Use abs(corr) for clustering")
    return p.parse_args()


def build_components(adj: np.ndarray) -> list[list[int]]:
    n = adj.shape[0]
    visited = np.zeros(n, dtype=bool)
    comps = []
    for i in range(n):
        if visited[i]:
            continue
        # BFS/DFS
        stack = [i]
        visited[i] = True
        comp = []
        while stack:
            v = stack.pop()
            comp.append(v)
            nbrs = np.where(adj[v])[0]
            for u in nbrs:
                if not visited[u]:
                    visited[u] = True
                    stack.append(u)
        comps.append(comp)
    return comps


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    corr = np.load(args.corr, mmap_mode="r")
    if corr.ndim != 2 or corr.shape[0] != corr.shape[1]:
        raise ValueError(f"Correlation matrix must be square, got {corr.shape}")

    n = corr.shape[0]
    # Build adjacency matrix for thresholded abs(corr), excluding diagonal
    if args.use_abs:
        vals = np.abs(corr)
    else:
        vals = corr
    adj = vals >= args.threshold
    np.fill_diagonal(adj, False)

    comps = build_components(adj)

    # Medoid selection for each component
    clusters = []
    for cid, comp in enumerate(comps):
        comp = sorted(comp)
        if len(comp) == 1:
            medoid = comp[0]
        else:
            sub = vals[np.ix_(comp, comp)]
            # distance = 1 - abs_corr
            dist = 1.0 - sub
            mean_dist = dist.mean(axis=1)
            medoid = comp[int(mean_dist.argmin())]
        clusters.append({
            "cluster_id": int(cid),
            "members": [int(x) for x in comp],
            "size": int(len(comp)),
            "medoid": int(medoid),
        })

    meta = {
        "corr_path": args.corr,
        "threshold": args.threshold,
        "use_abs": bool(args.use_abs),
        "n_tracks": int(n),
        "n_clusters": int(len(clusters)),
    }

    (outdir / "clusters.json").write_text(json.dumps({"meta": meta, "clusters": clusters}))


if __name__ == "__main__":
    main()
