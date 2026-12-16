# Journal supplementary inputs

The ten Supplementary Data S1–S10 workbooks accompany the manuscript and are submitted to the journal. They are not redistributed in this code repository or its archive.

Obtain the workbooks accompanying the article (before publication, use the submission package supplied by the authors), then run from the repository root:

```sh
python scripts/prepare_inputs.py --supplementary-dir /path/to/Supplementary_Data
```

This checks the published filenames and SHA256 values before copying files here. The filenames and checksums are in `checksums/journal_supplements.json`. Workbooks placed here are excluded from Git. No controlled TCGA inputs belong in this directory.
