"""Test the mean rank across four Enformer track groups using matched variants."""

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

    mean_ranks = {variant: sum(values.values()) / len(GROUPS) for variant, values in ranks.items()}
    focal_rank = mean_ranks[focal_id]
    count = sum(mean_ranks[variant] <= focal_rank for variant in null)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "joint_variant_scores.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["mut_id", "is_focal", *[g + "_rank" for g in GROUPS.values()],
                         "mean_rank"])
        for v in sorted(profiles, key=mean_ranks.get):
            writer.writerow([v, int(v == focal_id), *[ranks[v][g] for g in GROUPS.values()],
                             mean_ranks[v]])
    print(f"Focal mean rank = {focal_rank:.2f}, matched variants with equal or lower mean rank = {count}/{len(null)}, "
          f"empirical P = {(count + 1) / n:.9f}")


if __name__ == "__main__":
    main()
