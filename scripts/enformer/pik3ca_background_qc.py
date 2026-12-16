"""Shared identity, sequence and result gates for corrected PIK3CA nulls.

Standard library only, so preparation and merge need no inference environment.
"""
from __future__ import annotations

import csv
import hashlib
import math
from collections import Counter
from pathlib import Path

FOCAL_KEY = ('GRCh38', 'chr3', 179203524, 'G', 'C')
INPUT_LENGTH = 393216


def allele_key(row):
    chrom = str(row['Chromosome']).strip()
    chrom = 'chr' + chrom[3:] if chrom.lower().startswith('chr') else 'chr' + chrom
    if chrom in ('chrMT', 'chrM'):
        chrom = 'chrM'
    return ('GRCh38', chrom, int(row['Start_Position']),
            str(row['ref_allele']).upper(), str(row['mut_allele']).upper())


def allele_id(row):
    return ':'.join(map(str, allele_key(row)))


def assert_unique_alleles(rows, allow_focal=True):
    seen = set()
    ids = set()
    for row in rows:
        key = allele_key(row)
        if key in seen:
            raise ValueError(f'Duplicate genomic allele: {key}')
        if row['mut_id'] in ids:
            raise ValueError(f'Duplicate mut_id: {row["mut_id"]}')
        if not allow_focal and key == FOCAL_KEY:
            raise ValueError('Focal allele leaked into background')
        seen.add(key)
        ids.add(row['mut_id'])


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def read_csv(path):
    with Path(path).open(newline='') as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


class ReadOnlyFasta:
    """Random reads from existing .fai; never creates an index beside a source."""
    def __init__(self, directory, index_cache=None):
        self.directory = Path(directory)
        self.index_cache = Path(index_cache) if index_cache else None
        self.indices = {}

    def locate(self, chrom):
        if chrom not in self.indices:
            number = chrom.removeprefix('chr')
            choices = [self.directory / f'Homo_sapiens.GRCh38.dna_sm.chromosome.{number}.fa',
                       self.directory / f'{chrom}.fa']
            path = next((p for p in choices if p.is_file()), None)
            if path is None:
                raise FileNotFoundError(f'Missing chromosome FASTA: {chrom} in {self.directory}')
            index = Path(str(path) + '.fai')
            if not index.is_file():
                if self.index_cache is None:
                    raise FileNotFoundError(f'FASTA index missing; provide a writable index_cache: {index}')
                self.index_cache.mkdir(parents=True, exist_ok=True)
                index = self.index_cache / (path.name + '.fai')
                if not index.exists():
                    # Build a standard index in our output directory, never in
                    # the shared reference directory; validate line geometry.
                    with path.open('rb') as handle:
                        header = handle.readline()
                        if not header.startswith(b'>'):
                            raise ValueError(f'Invalid FASTA header: {path}')
                        offset = handle.tell()
                        first = handle.readline()
                        bases, width = len(first.rstrip(b'\r\n')), len(first)
                        length = bases
                        short = False
                        for line in handle:
                            n = len(line.rstrip(b'\r\n'))
                            if short or line.startswith(b'>') or n > bases or (n == bases and len(line) != width):
                                raise ValueError(f'Unsupported FASTA layout: {path}')
                            short = n < bases
                            length += n
                    index.write_text(f'{header[1:].split()[0].decode()}\t{length}\t{offset}\t{bases}\t{width}\n')
            lines = index.read_text().splitlines()
            if len(lines) != 1:
                raise ValueError(f'Expected single chromosome FASTA: {path}')
            fields = lines[0].split('\t')
            self.indices[chrom] = (path, *map(int, fields[1:5]))
        return self.indices[chrom]

    def sequence(self, chrom, start, end):
        path, length, offset, bases, width = self.locate(chrom)
        if start < 1 or end > length or end < start:
            raise ValueError('input_outside_chromosome')
        first = offset + ((start - 1) // bases) * width + (start - 1) % bases
        last = offset + ((end - 1) // bases) * width + (end - 1) % bases
        with path.open('rb') as handle:
            handle.seek(first)
            seq = handle.read(last - first + 1).replace(b'\n', b'').replace(b'\r', b'').decode('ascii').upper()
        return seq

    def preflight(self, row):
        _, chrom, pos, ref, alt = allele_key(row)
        if len(ref) != 1 or len(alt) != 1 or ref not in 'ACGT' or alt not in 'ACGT' or ref == alt:
            return 'invalid_snv'
        _, length, *_ = self.locate(chrom)
        start = pos - INPUT_LENGTH // 2 + 1
        end = start + INPUT_LENGTH - 1
        if start < 1 or end > length:
            return 'input_outside_chromosome'
        seq = self.sequence(chrom, start, end)
        if len(seq) != INPUT_LENGTH:
            return 'input_length_mismatch'
        if seq[INPUT_LENGTH // 2 - 1] != ref:
            return 'reference_allele_mismatch'
        if set(seq) - set('ACGTN'):
            return 'unsupported_sequence_symbol'
        return 'ok'


def metric_key(row):
    return row['claim_id'], row['cohort'], row['analysis_category']


def validate_metrics(rows, expected, variant=None):
    """All frozen groups must occur once, with their full finite track summary."""
    found = {}
    for row in rows:
        key = metric_key(row)
        if key in found:
            raise ValueError(f'Duplicate metric group: {key}')
        found[key] = row
        if variant is not None:
            if allele_key(row) != allele_key(variant) or int(row['target_tss_pos']) != int(variant['target_tss_pos']):
                raise ValueError('Metric allele/TSS differs from frozen candidate')
    if set(found) != set(expected):
        raise ValueError(f'Metric groups differ: missing={set(expected)-set(found)}, extra={set(found)-set(expected)}')
    for key, count in expected.items():
        row = found[key]
        if int(row['n_tracks']) != count or str(row['window_valid']) != '1':
            raise ValueError(f'Incomplete tracks or invalid window: {key}')
        for name in ('median_delta', 'mean_delta', 'q25_delta', 'q75_delta', 'min_delta', 'max_delta'):
            if not math.isfinite(float(row[name])):
                raise ValueError(f'Nonfinite {name}: {key}')


def diversity(rows):
    assert_unique_alleles(rows, allow_focal=False)
    genes = Counter(r.get('Gene', r.get('target_gene')) for r in rows)
    positions = {}
    for r in rows:
        _, chrom, pos, *_ = allele_key(r)
        positions.setdefault(chrom, []).append(pos)
    near = sum(b-a < 114688 for ps in positions.values() for a,b in zip(sorted(ps),sorted(ps)[1:]))
    def extent(name):
        values = sorted(float(r[name]) for r in rows if str(r.get(name,'')) and math.isfinite(float(r[name])))
        return {'min': values[0], 'median': values[len(values)//2], 'max': values[-1]} if values else None
    return {'n_unique_alleles': len(rows), 'n_unique_sites': len({allele_key(r)[:3] for r in rows}),
            'n_genes': len(genes), 'per_gene': dict(sorted(genes.items())), 'top_genes': genes.most_common(10),
            'n_transcripts': len({r.get('Transcript stable ID',r.get('target_transcript_id')) for r in rows}),
            'per_chromosome': dict(Counter(allele_key(r)[1] for r in rows)),
            'per_strand': dict(Counter(str(r['target_transcript_strand']) for r in rows)),
            'pik3ca_associated': sum(str(r.get('associated_with_PIK3CA','0'))=='1' for r in rows),
            'adjacent_pairs_within_output_length': near,
            'ranges': {k: extent(k) for k in ('abs_distance_to_tss_bp','context_gc_fraction','match_score','tss_bin_0based_if_centered')}}
