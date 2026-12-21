"""Calibrate the four-group Fisher statistic against intact matched variants."""

from bisect import bisect_left
import csv
import gzip
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/processed/enformer"
OUT = ROOT / "results/enformer"
GROUPS = {
    ("cage_tss_window_log", "all_tracks"): "cage_all",
    ("cage_tss_window_log", "cancer_tracks"): "cage_cancer",
    ("promoter_histone_tss_window_raw", "all_tracks"): "histone_all",
    ("promoter_histone_tss_window_raw", "cancer_tracks"): "histone_cancer",
}


def read_effects(stream):
    effects = {}
    for row in csv.DictReader(stream, delimiter="\t"):
        group = GROUPS[row["claim_id"], row["cohort"]]
        values = effects.setdefault(row["mut_id"], {})
        value = float(row["median_delta"])
        if group in values or not math.isfinite(value) or row["window_valid"] != "1":
            raise ValueError(f"Invalid or duplicate observation for {row['mut_id']} {group}")
        values[group] = value
    if any(set(values) != set(GROUPS.values()) for values in effects.values()):
        raise ValueError("Incomplete variant profiles")
    return effects


def main():
    with (DATA / "focal_metric_source.tsv").open() as stream:
        focal = read_effects(stream)
    with gzip.open(DATA / "null_distribution_source.tsv.gz", "rt") as stream:
        null = read_effects(stream)
    if len(focal) != 1 or len(null) != 1000 or focal.keys() & null.keys():
        raise ValueError("Expected a unique focal variant and 1,000 distinct null variants")
    focal_id = next(iter(focal))
    profiles = {**focal, **null}
    n = len(profiles)
    ordered = {g: sorted(v[g] for v in profiles.values()) for g in GROUPS.values()}
    ranks = {
        variant: {g: n - bisect_left(ordered[g], value) for g, value in profile.items()}
        for variant, profile in profiles.items()
    }
    with (DATA / "focal_test_details.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            family = {"CAGE": "cage", "Promoter histone": "histone"}[row["family_label"]]
            group = family + "_" + row["cohort"].split("_")[0]
            if ranks[focal_id][group] != int(row["rank_high"]):
                raise ValueError(f"Published focal rank mismatch for {group}")

    # Smaller integer products correspond to larger Fisher scores. Compare
    # products directly so ties at the focal threshold are counted exactly.
    products = {variant: math.prod(r.values()) for variant, r in ranks.items()}
    scores = {v: -2 * sum(math.log(k / n) for k in r.values()) for v, r in ranks.items()}
    count = sum(products[v] <= products[focal_id] for v in null)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "joint_variant_scores.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["mut_id", "is_focal", *[g + "_rank" for g in GROUPS.values()],
                         "rank_product", "fisher_statistic"])
        for v in sorted(profiles, key=products.get):
            writer.writerow([v, int(v == focal_id), *[ranks[v][g] for g in GROUPS.values()],
                             products[v], scores[v]])
    print(f"Fisher statistic = {scores[focal_id]:.6f}, null at or above = {count}/{len(null)}, "
          f"empirical P = {(count + 1) / n:.9f}")


if __name__ == "__main__":
    main()
