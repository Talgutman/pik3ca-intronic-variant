# Fixed-variant Enformer inference

Use a separate Python 3.10 environment: `python -m pip install -r requirements-enformer.txt`. These versions were verified in the completed corrected CPU run; no full background rerun is needed to validate the released aggregate results. Frozen model: EleutherAI/enformer-official-rough, revision affe5713ae9017460706a44108289b13c5fee16c, use_tf_gamma=False, CPU, 8 threads. First inference downloads the model if absent; `--local-files-only` requires a cached checkpoint.

From the package root:

```bash
python scripts/enformer/run_fixed_variants.py --check-inputs
python scripts/enformer/prepare_reference.py --out-dir external/grch38
python scripts/enformer/prepare_annotation_json.py --out-dir external/frozen_annotations
python scripts/enformer/run_fixed_variants.py --genome-dir external/grch38 --focal-only --out-dir results/enformer_focal
python scripts/enformer/run_fixed_variants.py --genome-dir external/grch38 --out-dir results/enformer_fixed
```

The reference preparer downloads Ensembl107 softmasked GRCh38 chromosome FASTAs only when absent and requires exact frozen SHA256 hashes. Existing verified local files can be supplied directly. The fixed CSV supplies strand-aware transcript coordinates, so inference does not need a new transcript query. The annotation exporter provides the corresponding frozen coordinate records for inspection; these are limited to fixed-list transcripts and do not reconstruct the full candidate-selection annotation collection.

The list contains the focal allele plus 1,000 unique selected null alleles and genomic annotations, without patient identifiers, specimen records or carrier memberships. Recreating selection from the full TCGA mutation pool is a separate controlled-input workflow documented in upstream_commands.md. Do not substitute the limited annotation export for the full Ensembl107 annotation input when recreating selection.

Compare the four focal metrics against data/processed/enformer/focal_metric_source.tsv and the four null distributions against null_distribution_source.tsv.gz, matching mut_id,claim_id,cohort. Machine/library numerical differences should be assessed at full precision rather than rounding before comparison. Public validation checks their 1,000-null counts and empirical P values without rerunning inference.

The released runner computes only CAGE and promoter-histone metrics for all retained tracks and the cancer subset. The full 5,313-track correlation matrix remains available for reconstructing medoid selection. The matched null includes eligible nonfocal PIK3CA variants and excludes the exact focal allele. After inference, run:

```bash
python scripts/enformer/merge_analyze_pik3ca_tier2_compact_metrics.py --shards_root results/enformer_fixed --out_dir results/enformer_comparison
```
