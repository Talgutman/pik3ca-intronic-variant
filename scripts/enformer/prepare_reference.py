"""Download frozen Ensembl107 GRCh38 softmasked chromosome FASTAs and verify exact hashes."""
from pathlib import Path
import argparse,csv,urllib.request,gzip,shutil,hashlib
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out-dir',required=True,type=Path);p.add_argument('--chromosomes',nargs='+',default=[str(i) for i in range(1,23)]+['X','Y']);a=p.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
F=Path(__file__).resolve().parents[2]/'data/processed/enformer/fixed_inputs'
with (F/'grch38p14_chromosome_sha256.tsv').open() as f:hashes={r['filename']:r['sha256'] for r in csv.DictReader(f,delimiter='\t')}
for chrom in a.chromosomes:
 name=f'Homo_sapiens.GRCh38.dna_sm.chromosome.{chrom}.fa';dest=a.out_dir/name
 if not dest.exists():
  url='https://ftp.ensembl.org/pub/release-107/fasta/homo_sapiens/dna/'+name+'.gz'
  with urllib.request.urlopen(url) as response,gzip.GzipFile(fileobj=response) as source,dest.open('wb') as out:shutil.copyfileobj(source,out)
 h=hashlib.sha256()
 with dest.open('rb') as f:
  for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
 if h.hexdigest()!=hashes[name]:raise ValueError(f'Frozen FASTA checksum mismatch: {dest}; do not use for reproduction')
 print(name,'verified')
