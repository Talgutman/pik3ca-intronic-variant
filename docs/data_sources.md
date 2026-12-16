# Data sources and identifiers

TCGA expression recovery used Broad GDAC's 28 January 2016 HiSeq RNA-seq V2 normalized-expression archives to recover full RNA aliquot barcodes and validate the PIK3CA values against the Xena inputs. `data/provenance/tcga_expression_archives.tsv` records all 22 archive URLs, archive/member checksums and source-row provenance. The withheld `data/processed/tcga_expression/specimen_audit.tsv.gz` records candidate specimens, exclusions, eligible specimens and the final selected population.

The mutation inputs came from the historical GDC-derived per-gene archive labeled `filtered_feb_2021`. Retained per-gene source-file checksums are recorded in `checksums/filtered_feb_2021_allgenes_gene_mut_table_sha256.tsv`; this inventory is a subset of the original archive listing. The original upstream GDC download manifest/release is not reconstructed here. Specimen-matched PIK3CA variant records supporting the expression sensitivity analysis require separately authorized inputs; see CONTROLLED_DATA_ACCESS.md.

ENCODE Hi-C accessions and file choices are in `data/processed/chromatin/source_components.tsv.gz`; public file URLs, region boundaries, resolution and normalization are in `source_provenance.tsv.gz` in that directory. The raw regional counts, same-distance counts, experiment QC and sensitivity records accompany them. The source component list covers both A549 datasets and the MCF-7 dataset described in the manuscript.

Figure 3A contains only CTCF ChIA-PET records: A549 experiment ENCSR911ZMB/file ENCFF790WGN and MCF-7 experiment ENCSR200VHL/file ENCFF633JWS. The overlapping cCRE is EH38E4320137, at GRCh38 chr3:179203436–179203598.

Population database results and source URLs are in `data/processed/population/database_provenance.tsv`. They describe the original queried releases, not necessarily the latest database releases.

Enformer uses checkpoint `EleutherAI/enformer-official-rough`, frozen revision `affe5713ae9017460706a44108289b13c5fee16c`, with the implementation documented in `upstream_frozen_enformer_implementation.md`. Genome and annotation input checksums are provided under `checksums/`. The annotation inventory is a retained subset of the original source listing; its retained and original counts are recorded in `reference_checksum_summary.json`.

Experimental individual measurements and final calculations are in Supplementary Data S3–S10. Detailed xenograft dosing records are in `data/processed/xenograft_treatment/dosing_records.tsv.gz`. Historical filenames, cell references and `source_archive/` strings identify original records; they are provenance labels, not file dependencies in this repository.


Current corrected Enformer outputs use the all-genes background of 1,000 unique variants and strand-aware TSS assignment. See fixed_variant_inference.md and data/provenance/enformer_metric_source.json for the current input and result identities.

## Regulatory annotation provenance
The cCRE is ENCODE registry v4 element EH38E4320137. The frozen UCSC record was retrieved on 2026-04-27 from `/gbdb/hg38/encode4/ccre/encodeCcreRegistry.bb` through the UCSC API. Its GRCh38 interval, chr3:179203436–179203598, uses 0-based half-open coordinates. See Moore et al., https://doi.org/10.1038/s41586-025-09909-9.

SCREEN/rE2G PIK3CA self-promoter intervals were 179147071–179149372 in A549 (ENCFF454PSH, ENCFF421USO) and the union 179147083–179149488 in MCF-7. The latter combines overlapping intervals from ENCSR889UTZ (ENCFF105AEZ, ENCFF147HVP; 179147790–179149019) and ENCSR322JOG (ENCFF213ORL, ENCFF496SMW; 179147083–179148952 and 179148988–179149488). The ENCSR322JOG annotation is from 100 nM estradiol for 1 hour; no estradiol treatment is listed for ENCSR889UTZ. These intervals define annotation overlap, not a measured mutation-induced change in looping. Gray contextual MCF-7 loops use ENCFF099WJR.

## Hi-C metadata coverage
The frozen extraction provenance table has 579 component records. Of these, 390 contain the full extraction metadata; 189 reused cached components and lack the six extraction-detail fields (public URL, chromosome, resolution, start, end and normalization). File accessions, source paths, status and checksums are retained. Analysis-wide settings are chr3:178990000–179645000, 5-kb bins and unnormalized observed counts. These documented settings do not fill in or imply recovery of missing per-file metadata.

## Population resources
The frozen release table distinguishes legacy 1000 Genomes Phase 3 (https://doi.org/10.1038/nature15393), newer population datasets, gnomAD (https://doi.org/10.1038/s41586-023-06045-0) and ClinGen Allele Registry (https://doi.org/10.1002/humu.23637). Dataset versions in the provenance table govern the reported observations; publication dates do not substitute for release versions.

Release documentation: [gnomAD v4.1](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/) and [NCBI dbSNP](https://www.ncbi.nlm.nih.gov/snp/).
