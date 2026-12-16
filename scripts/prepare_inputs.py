"""Stage journal supplements or fetch the versioned medoid correlation matrix."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import sys
import urllib.request

ROOT = Path(__file__).resolve().parents[1]


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def supplements(source=None):
    destination = ROOT / 'data/supplementary'
    records = json.loads((ROOT / 'checksums/journal_supplements.json').read_text())
    source = Path(source).expanduser().resolve() if source else destination
    # Validate every input before copying any files.
    for record in records:
        path = source / record['file']
        if not path.is_file():
            raise ValueError(
                f'Missing journal supplement: {path.name}. Obtain Supplementary Data '
                'S1–S10 from the article (or the authors\' submission package before '
                'publication), then run python scripts/prepare_inputs.py '
                '--supplementary-dir /path/to/Supplementary_Data.'
            )
        if sha256(path) != record['sha256']:
            raise ValueError(f'SHA256 mismatch for {path.name}; no files copied.')
    destination.mkdir(parents=True, exist_ok=True)
    if source.resolve() != destination.resolve():
        for record in records:
            shutil.copy2(source / record['file'], destination / record['file'])
    print(f'Verified {len(records)} journal supplementary workbooks.')


def correlation():
    record, = json.loads((ROOT / 'checksums/large_inputs.json').read_text())
    destination = ROOT / record['file']
    if destination.exists():
        if sha256(destination) == record['sha256']:
            print('Correlation matrix already present; SHA256 verified, no download.')
            return
        raise ValueError('Existing correlation matrix has an unexpected SHA256; '
                         'move it aside before downloading the frozen release.')
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(destination.suffix + '.part')
    request = urllib.request.Request(record['url'], headers={'User-Agent': 'PIK3CA-reproduction/1.0.0'})
    with urllib.request.urlopen(request, timeout=120) as response, temporary.open('wb') as handle:
        shutil.copyfileobj(response, handle)
    if temporary.stat().st_size != record['bytes'] or sha256(temporary) != record['sha256']:
        raise ValueError('Downloaded correlation matrix failed integrity verification; '
                         'the .part file was not installed.')
    temporary.replace(destination)
    print('Downloaded correlation matrix; size and SHA256 verified.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--supplementary-dir', type=Path)
    parser.add_argument('--check-supplementary', action='store_true')
    parser.add_argument('--fetch-correlation', action='store_true')
    args = parser.parse_args()
    if not (args.supplementary_dir or args.check_supplementary or args.fetch_correlation):
        parser.error('Choose --supplementary-dir, --check-supplementary or --fetch-correlation.')
    try:
        if args.supplementary_dir or args.check_supplementary:
            supplements(args.supplementary_dir)
        if args.fetch_correlation:
            correlation()
    except (ValueError, OSError) as error:
        print(f'Input preparation failed: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
