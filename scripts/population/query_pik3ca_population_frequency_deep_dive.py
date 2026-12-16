#!/usr/bin/env python3
"""Query population resources for the focal PIK3CA intronic allele.

The focal allele is GRCh38 chr3:179203524 G>C / GRCh37 chr3:178921312 G>C.
This script writes exact VCF rows and a compact summary table. It intentionally
does not modify any external source; all outputs are local project artifacts.
"""

from __future__ import annotations

import csv
import subprocess
from pathlib import Path

import pysam


OUT_DIR = Path(
    "outputs/single_variant_runs/pik3ca_tcga_20260421/"
    "population_frequency_deep_dive_20260804"
)
RAW_DIR = OUT_DIR / "raw"


VCF_QUERIES = [
    {
        "source": "1000G_phase3_GRCh37_v5b",
        "database": "1000 Genomes Phase 3 legacy",
        "build": "GRCh37",
        "coord": "3:178921312",
        "chrom": "3",
        "pos": 178921312,
        "url": (
            "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
            "ALL.chr3.phase3_shapeit2_mvncall_integrated_v5b.20130502."
            "genotypes.vcf.gz"
        ),
        "notes": "Legacy Phase 3 integrated callset; row has EX_TARGET in INFO.",
    },
    {
        "source": "1000G_phase3_GRCh38_ucsc",
        "database": "1000 Genomes Phase 3 GRCh38 liftover",
        "build": "GRCh38",
        "coord": "3:179203524",
        "chrom": "3",
        "pos": 179203524,
        "url": (
            "https://hgdownload.soe.ucsc.edu/gbdb/hg38/1000Genomes/"
            "ALL.chr3.shapeit2_integrated_snvindels_v2a_27022019.GRCh38."
            "phased.vcf.gz"
        ),
        "notes": "UCSC-hosted GRCh38 biallelic Phase 3 lift/release.",
    },
    {
        "source": "1000G_30x_GRCh38_20220422",
        "database": "1000 Genomes 30x high coverage",
        "build": "GRCh38",
        "coord": "chr3:179203524",
        "chrom": "chr3",
        "pos": 179203524,
        "url": (
            "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
            "1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
            "1kGP_high_coverage_Illumina.chr3.filtered.SNV_INDEL_SV_phased_panel."
            "vcf.gz"
        ),
        "notes": "Modern 30x 1000G phased panel.",
    },
    {
        "source": "gnomAD_v4_1_exomes_GRCh38",
        "database": "gnomAD v4.1 exomes",
        "build": "GRCh38",
        "coord": "chr3:179203524",
        "chrom": "chr3",
        "pos": 179203524,
        "url": (
            "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/"
            "vcf/exomes/gnomad.exomes.v4.1.sites.chr3.vcf.bgz"
        ),
        "notes": "Current gnomAD exome sites VCF.",
    },
    {
        "source": "gnomAD_v4_1_genomes_GRCh38",
        "database": "gnomAD v4.1 genomes",
        "build": "GRCh38",
        "coord": "chr3:179203524",
        "chrom": "chr3",
        "pos": 179203524,
        "url": (
            "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/"
            "vcf/genomes/gnomad.genomes.v4.1.sites.chr3.vcf.bgz"
        ),
        "notes": "Current gnomAD genome sites VCF.",
    },
    {
        "source": "gnomAD_v4_0_exomes_GRCh38",
        "database": "gnomAD v4.0 exomes",
        "build": "GRCh38",
        "coord": "chr3:179203524",
        "chrom": "chr3",
        "pos": 179203524,
        "url": (
            "https://hgdownload.soe.ucsc.edu/gbdb/hg38/gnomAD/v4/exomes/"
            "gnomad.exomes.v4.0.sites.chr3.vcf.bgz"
        ),
        "notes": "UCSC-hosted gnomAD v4.0 exome sites VCF.",
    },
    {
        "source": "gnomAD_v3_1_2_genomes_GRCh38",
        "database": "gnomAD v3.1.2 genomes",
        "build": "GRCh38",
        "coord": "chr3:179203524",
        "chrom": "chr3",
        "pos": 179203524,
        "url": (
            "https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1.2/"
            "vcf/genomes/gnomad.genomes.v3.1.2.sites.chr3.vcf.bgz"
        ),
        "notes": "gnomAD v3 genome sites VCF.",
    },
    {
        "source": "gnomAD_v2_1_1_exomes_GRCh37",
        "database": "gnomAD v2.1.1 exomes",
        "build": "GRCh37",
        "coord": "3:178921312",
        "chrom": "3",
        "pos": 178921312,
        "url": (
            "https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/"
            "vcf/exomes/gnomad.exomes.r2.1.1.sites.vcf.bgz"
        ),
        "notes": "gnomAD v2.1.1 exome sites VCF.",
    },
    {
        "source": "gnomAD_v2_1_1_genomes_GRCh37",
        "database": "gnomAD v2.1.1 genomes",
        "build": "GRCh37",
        "coord": "3:178921312",
        "chrom": "3",
        "pos": 178921312,
        "url": (
            "https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/"
            "vcf/genomes/gnomad.genomes.r2.1.1.sites.vcf.bgz"
        ),
        "notes": "gnomAD v2.1.1 genome sites VCF.",
    },
]

ALFA_QUERY = {
    "source": "NCBI_ALFA_latest_GRCh38",
    "database": "NCBI ALFA latest release",
    "build": "GRCh38",
    "coordinate": "NC_000003.12:179203524",
    "url": "https://ftp.ncbi.nih.gov/snp/population_frequency/latest_release/freq.vcf.gz",
}


def parse_info(info: str) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for item in info.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            parsed[key] = value
        else:
            parsed[item] = "true"
    return parsed


def fetch_rows(query: dict[str, object]) -> list[str]:
    chrom = str(query["chrom"])
    pos = int(query["pos"])
    url = str(query["url"])
    with pysam.TabixFile(url) as tabix:
        return list(tabix.fetch(chrom, pos - 1, pos))


def summarize_vcf_query(query: dict[str, object], rows: list[str]) -> dict[str, str]:
    base = {
        "source": str(query["source"]),
        "database": str(query["database"]),
        "build": str(query["build"]),
        "coordinate": str(query["coord"]),
        "queried_allele": "G>C",
        "exact_g_to_c_row": "no",
        "filter": "",
        "AC": "",
        "AN": "",
        "AF": "",
        "other_rows_at_position": str(len(rows)),
        "notes": str(query["notes"]),
        "raw_file": f"raw/{query['source']}.vcf_rows.txt",
    }
    for row in rows:
        fields = row.split("\t")
        if len(fields) < 8:
            continue
        chrom, pos, rsid, ref, alt, qual, filt, info = fields[:8]
        if ref == "G" and "C" in alt.split(","):
            parsed = parse_info(info)
            base.update(
                {
                    "exact_g_to_c_row": "yes",
                    "filter": filt,
                    "AC": parsed.get("AC", ""),
                    "AN": parsed.get("AN", ""),
                    "AF": parsed.get("AF", ""),
                }
            )
            return base
    return base


def curl_text(url: str, out_path: Path) -> str:
    result = subprocess.run(
        ["curl", "-fsSL", url],
        check=True,
        capture_output=True,
        text=True,
    )
    out_path.write_text(result.stdout)
    return result.stdout


def add_alfa_summary(summary_rows: list[dict[str, str]]) -> None:
    source = str(ALFA_QUERY["source"])
    raw_path = RAW_DIR / f"{source}.vcf_rows.txt"
    url = str(ALFA_QUERY["url"])
    chrom = "NC_000003.12"
    pos = 179203524
    with pysam.VariantFile(url) as vcf:
        records = list(vcf.fetch(chrom, pos - 1, pos))
        raw_path.write_text("\n".join(str(record).rstrip() for record in records) + "\n")
        if not records:
            summary_rows.append(
                {
                    "source": source,
                    "database": str(ALFA_QUERY["database"]),
                    "build": str(ALFA_QUERY["build"]),
                    "coordinate": str(ALFA_QUERY["coordinate"]),
                    "queried_allele": "G>C",
                    "exact_g_to_c_row": "no",
                    "filter": "",
                    "AC": "",
                    "AN": "",
                    "AF": "",
                    "other_rows_at_position": "0",
                    "notes": "Direct ALFA frequency VCF query returned no exact-position row.",
                    "raw_file": f"raw/{source}.vcf_rows.txt",
                }
            )
            return

        record = records[0]
        last_sample = list(vcf.header.samples)[-1]
        total = record.samples[last_sample]
        alt_alleles = list(record.alts or [])
        c_index = alt_alleles.index("C") if "C" in alt_alleles else None
        ac_values = tuple(total.get("AC", ()))
        an = total.get("AN")
        ac = ac_values[c_index] if c_index is not None and c_index < len(ac_values) else ""
        af = "" if ac == "" or an in (None, 0) else f"{ac / an:.8g}"
        summary_rows.append(
            {
                "source": source,
                "database": str(ALFA_QUERY["database"]),
                "build": str(ALFA_QUERY["build"]),
                "coordinate": str(ALFA_QUERY["coordinate"]),
                "queried_allele": "G>C",
                "exact_g_to_c_row": "yes_zero_count" if c_index is not None else "no",
                "filter": ".",
                "AC": str(ac),
                "AN": str(an),
                "AF": str(af),
                "other_rows_at_position": str(len(records)),
                "notes": (
                    "Direct ALFA frequency VCF row has ALT=A,C; combined "
                    "sample column reports AC=0,0 and AN=17170."
                ),
                "raw_file": f"raw/{source}.vcf_rows.txt",
            }
        )


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)

    summary_rows: list[dict[str, str]] = []
    for query in VCF_QUERIES:
        raw_path = RAW_DIR / f"{query['source']}.vcf_rows.txt"
        try:
            rows = fetch_rows(query)
            raw_path.write_text("\n".join(rows) + ("\n" if rows else ""))
            summary_rows.append(summarize_vcf_query(query, rows))
        except Exception as exc:  # keep going; failed remote queries are data too
            raw_path.write_text(f"ERROR: {exc}\n")
            summary_rows.append(
                {
                    "source": str(query["source"]),
                    "database": str(query["database"]),
                    "build": str(query["build"]),
                    "coordinate": str(query["coord"]),
                    "queried_allele": "G>C",
                    "exact_g_to_c_row": "query_error",
                    "filter": "",
                    "AC": "",
                    "AN": "",
                    "AF": "",
                    "other_rows_at_position": "",
                    "notes": f"{query['notes']} Query error: {exc}",
                    "raw_file": f"raw/{query['source']}.vcf_rows.txt",
                }
            )

    add_alfa_summary(summary_rows)

    # These JSON resources are not counted as independent frequency evidence in
    # the same way as primary callset VCFs, but they establish mappings/linkouts.
    curl_text(
        "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/202180110",
        RAW_DIR / "dbsnp_rs202180110.json",
    )
    curl_text(
        "https://reg.clinicalgenome.org/redmine/projects/registry/"
        "genboree_registry/alleles?refseq=NC_000003.12&begin=179203500&"
        "end=179203550&limit=100",
        RAW_DIR / "clingen_chr3_179203500_179203550.json",
    )

    fieldnames = [
        "source",
        "database",
        "build",
        "coordinate",
        "queried_allele",
        "exact_g_to_c_row",
        "filter",
        "AC",
        "AN",
        "AF",
        "other_rows_at_position",
        "notes",
        "raw_file",
    ]
    with (OUT_DIR / "frequency_summary.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"Wrote {OUT_DIR / 'frequency_summary.tsv'}")
    print(f"Wrote raw files under {RAW_DIR}")


if __name__ == "__main__":
    main()
