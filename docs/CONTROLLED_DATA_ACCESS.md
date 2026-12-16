# Controlled TCGA inputs

Individual-level mutation calls, carrier labels linked to individuals, specimen matching and exclusion ledgers, and mutation-linked expression observations are intentionally not distributed. Hashing or replacing patient identifiers is not used as a substitute for access control. Aggregate published statistics remain available.

## Authorization and retrieval
1. The PI requests access to the relevant TCGA controlled datasets through dbGaP using an eRA Commons account. Obtain the required institutional approval and add authorized laboratory members. dbGaP is the database of Genotypes and Phenotypes; the authorization is an approved Data Access Request (DAR), subject to its Data Use Certification (DUC).
2. After authorization, sign in to the GDC portal and obtain the permitted controlled files using the GDC Data Transfer Tool and a token. Keep tokens, raw files, derived individual records and outputs only in institutionally approved controlled-data storage. Never commit them to GitHub or upload them to this archive.
3. The historical lab manifest identifies MuTect DR-10.0 protected MAFs. The complete processing chain to filtered_feb_2021/AllGenes is not reconstructed. Historical UUIDs may no longer resolve in the current portal; consult GDC support about archival availability rather than silently substituting current files.
4. In an approved secure compute workspace, obtain the matching RNA expression sources listed in data/provenance/tcga_expression_archives.tsv. Reconstruct the specimen matching, quality exclusions and selected populations according to the manuscript Methods. docs/controlled_input_schemas.json lists the withheld input columns, not the records. Source-file hashes are under checksums/.
5. Only within that approved workspace, arrange the reconstructed files at the documented relative paths and run scripts/validate_specimens.py, scripts/reproduce_expression.py, scripts/figure2.py and scripts/validate_results.py. These scripts are preserved for authorized use. They cannot run completely from the public archive alone. Their generated outputs can contain controlled-derived records and must remain in that workspace.

The public default command skips individual-level TCGA analyses and Figure 2. The --all command runs validate_results.py in its aggregate-only mode, explicitly marking the absent individual-level checks as NOT_RUN. There is no claim that the public package independently reconstructs the frozen individual-level inputs from GDC. Its aggregate statistics and remaining figures are reproducible from bundled files.

Official instructions:
https://gdc.cancer.gov/access-data/obtaining-access-controlled-data
https://gdc.cancer.gov/access-data/data-access-policies
https://grants.nih.gov/policy-and-compliance/policy-topics/sharing-policies/accessing-data/certification-agreement
