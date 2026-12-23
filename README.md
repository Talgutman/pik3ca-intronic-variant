# PIK3CA intronic-variant manuscript code

Version 1.2.0 accompanies *An intronic PIK3CA mutation is associated with increased PIK3CA expression and PI3K-dependent cancer cell growth*.

Repository: https://github.com/Talgutman/pik3ca-intronic-variant

Original project code and author-generated supporting files are available for all noncommercial use under [LICENSE](LICENSE). Commercial use requires separate written permission from Prof. Tamir Tuller (tamirtul@post.tau.ac.il). Third-party materials retain their original terms. This is a custom noncommercial license, not an OSI-approved open-source license.

## Reproduce the figures

Use Python 3.12 and install `requirements.txt`; `requirements-tested.txt` records the tested environment. Obtain Supplementary Data S1–S10 from the article's supplementary files (or, before publication, the authors' submission package), then run:

```sh
python scripts/prepare_inputs.py --supplementary-dir /path/to/Supplementary_Data
python scripts/reproduce.py
```

The default command recreates Figures 1, 3–5 and S1–S3. `python scripts/reproduce.py --all` additionally repeats Hi-C component selection, count aggregation and sensitivity summaries; verifies ChIA-PET anchor overlaps; reproduces xenograft TGI and treatment-arm comparisons; and runs numerical validation. `--strict-pixels` requires the tested fonts/rendering environment. See [reproduction scope](docs/reproduction_scope.md).

Figure 2 and individual-level TCGA expression/co-mutation tests require separately authorized controlled inputs. See [controlled-data access](docs/CONTROLLED_DATA_ACCESS.md) for dbGaP/GDC instructions, input schemas and the historical provenance limitation. Missing controlled checks are explicitly reported as NOT_RUN. No complete public-only reproduction of these tests is claimed.

## Contents

`scripts/` contains analysis and plotting code. `data/processed/` contains aggregate reported results, chromatin counts and Enformer metrics; `data/figures/` contains permitted plot inputs; `data/provenance/` and `checksums/` record source information and hashes. `assets/` contains attributed artwork. The ten supplementary workbooks are submitted with the manuscript, not deposited in this repository or code archive; their required filenames and checksums are provided.

The 107.68 MiB medoid correlation matrix exceeds GitHub's ordinary file limit and is supplied as a versioned release asset (and within the full code archive). For a Git checkout, obtain it only when needed for medoid reconstruction:

```sh
python scripts/prepare_inputs.py --fetch-correlation
python scripts/medoids/reproduce_medoids.py
```

The retrieval script verifies the frozen SHA256 before installing the file. No download is needed if the matching matrix is already present. See [medoid reconstruction](docs/medoid_reproduction.md) and [fixed-variant Enformer inference](docs/fixed_variant_inference.md) for the separate upstream workflows and environments.

## Validation and version history

Version 1.2.0 reports the arithmetic mean of the four track-group ranks in place of the Fisher statistic used in v1.1.0. Run `python scripts/reproduce_enformer_joint_test.py` to rank median effects within each group for the focal variant and the same 1,000 matched variants. Each group contributes equally. The focal mean rank is 82.25 (rank 1 denotes the largest effect). Of the matched variants, 44 had an equal or lower mean rank, giving a one-sided empirical P value of 45/1,001 (0.045). The script writes the four group ranks and their mean to `results/enformer/joint_variant_scores.tsv` and also runs with `--all`.

The December 15 baseline passed 59 public numerical checks and reproduced seven public-input figures with identical pixels; the controlled-input check was NOT_RUN. Version 1.0.0 restored Figure 1 typography and updated release packaging without changing numerical results. Figure 1 was regenerated and inspected; the remaining figures and analysis inputs were preserved. The reported between-clone TGI P values use Holm correction across all four drug-dose contrasts (`p_holm_four`).

This repository starts with a fresh final snapshot. It contains no prior private Git history, controlled individual records, mutation-linked expression values, specimen audits or carrier-ID lists. The release archive excludes version-control history and local caches.

## Artwork

The Figure 1B pathway illustration was generated with AI assistance during figure preparation. Icon sources, contributors, licenses and modifications are recorded in [asset attribution](assets/bioicons/ATTRIBUTION.md).
