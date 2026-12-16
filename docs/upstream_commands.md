# Upstream commands

The fixed focal-plus-1000-null workflow, exact reference preparation and frozen transcript-coordinate export are documented in [fixed_variant_inference.md](fixed_variant_inference.md). The commands below recreate upstream selection and require external or controlled inputs; they are separate from inference on the supplied fixed list.

The mutation-frequency analysis uses its original mutation-based denominator, not the selected expression population:

```bash
python scripts/tcga/extract_pik3ca_tcga_carrier_fraction.py \
  --pik3ca_table PATH_TO_PIK3CA_GeneMutTble.txt \
  --denom_root PATH_TO_COHORT_MUTATION_TABLES \
  --out_dir results/carrier_frequency
```

The frozen Enformer workflow should run in its own environment, using the versions and implementation details recorded in `upstream_frozen_enformer_implementation.md`. It is not part of the plotting environment in `requirements.txt`.

```bash
python scripts/enformer/prepare_pik3ca_tier2_matched_context_pool.py \
  --allgenes_root PATH_TO_GENE_MUTATION_TABLES \
  --annotation_json_dir PATH_TO_ENSEMBL107_ANNOTATIONS \
  --include_focal_gene_null_candidates \
  --require_ref G --require_alt C \
  --max_abs_distance_delta_bp 10000 --max_null_variants 1000 \
  --out_dir results/matched_null

python scripts/enformer/run_enformer_tier2_compact_metrics.py \
  --variants_path results/matched_null/tier2_pik3ca_matched_context_variants_for_enformer.csv \
  --cage_tracks_csv PATH_TO_RETAINED_CAGE_TRACKS \
  --noncage_tracks_csv PATH_TO_RETAINED_NONCAGE_TRACKS \
  --genome_chr_dir PATH_TO_GRCH38_CHROMOSOME_FASTA \
  --out_dir results/enformer_compact
```

Input checksums are provided in `checksums/`. The retained track identities are in Supplementary Data S1. Local empirical-null validation uses the deposited frozen metrics and does not require a GPU.

`scripts/population/query_pik3ca_population_frequency_deep_dive.py` preserves the original population-query URLs and coordinates. It requires `pysam` and network access. Running it now queries remote resources at execution time; it does not replace the frozen database provenance table automatically.
