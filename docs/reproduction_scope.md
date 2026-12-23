# Reproduction scope

The public default command reproduces Figures 1, 3–5 and S1–S3 from bundled inputs plus the journal supplementary workbooks. Figure 2 requires withheld mutation-linked expression observations; its code is retained for authorized use.

`python scripts/reproduce.py --all` additionally repeats the 200,000-resample xenograft TGI bootstrap and Hi-C count aggregation. The aggregate expression/co-mutation statistics and Enformer null metrics remain available, but individual-level TCGA selection, permutation tests and matching checks require controlled inputs obtained separately.

See CONTROLLED_DATA_ACCESS.md for authorization, input schemas, secure execution and the unresolved historical processing-chain limitation. Do not upload controlled inputs or outputs to this repository. The repository does not itself download protected data or provide credentials. Upstream inference requires the documented reference inputs, checkpoint and compute environment; it is not part of the default command.

Published summary statistics are distinguished from individual carrier records. Public source terms remain applicable, and original project code and author-generated data are covered by LICENSE for all noncommercial use.

## Additional reproduction steps
- `python scripts/reproduce_enformer_joint_test.py` reproduces the one-sided empirical P value for the mean rank across the four track groups from the public Enformer profiles and writes the per-variant ranks and their means reported in Supplementary Data S1.
- `python scripts/select_hic_components.py` reconstructs the 578 selected MAPQ-30 components from frozen metadata for the 2,048-file catalog, without using contact counts.
- `python scripts/reproduce_chromatin.py` recombines raw regional counts and reproduces the 194-group primary result, three focused tests, all 15 sensitivity summaries and 722 sensitivity group records.
- `python scripts/reproduce_chiapet.py` verifies the two focused promoter/cCRE overlaps. With `--bedpe-dir PATH`, it selects the focused loops from the released BEDPE files and verifies membership of all contextual plotted records. It does not call loops from sequencing reads.
- `python scripts/reproduce_treatment_arms.py` reproduces all eight day-21 active-versus-vehicle exact tests, eight-test Holm correction and 20,000-resample percentile TGI intervals. The separate `reproduce_tgi_bootstrap.py` reproduces the 200,000-resample between-clone comparisons and four-dose Holm correction.

After staging the journal workbooks with `scripts/prepare_inputs.py`, these checks run with `--all`. Upstream raw Hi-C extraction requires separately obtained `.hic` files and native `hic-straw`: `python scripts/extract_hic_counts.py --hic-dir PATH --out results/chromatin/extracted_counts.tsv.gz`. It compares extracted counts with the frozen regional counts before writing. Files must be named ACCESSION.hic; accessions and ENCODE URLs are in the source tables. No source files are downloaded by the default workflow. The original genome-wide BEDPE and .hic extraction steps have not been rerun for this package refresh.
