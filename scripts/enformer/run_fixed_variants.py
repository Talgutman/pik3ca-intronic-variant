"""Run the frozen focal allele and/or 1000 corrected null variants on CPU."""
from pathlib import Path
import argparse,csv,json,hashlib,subprocess,sys
R=Path(__file__).resolve().parents[2];F=R/'data/processed/enformer/fixed_inputs'
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--genome-dir',type=Path);p.add_argument('--out-dir',type=Path,default=R/'results/enformer_fixed');p.add_argument('--focal-only',action='store_true');p.add_argument('--check-inputs',action='store_true');p.add_argument('--local-files-only',action='store_true');a=p.parse_args()
m=json.loads((F/'manifest.json').read_text());assert hashlib.sha256((F/'variants.csv').read_bytes()).hexdigest()==m['variants_sha256']
with (F/'variants.csv').open() as f:rows=list(csv.DictReader(f))
assert len(rows)==1001 and sum(int(r['is_focal']) for r in rows)==1
assert len({(r['Chromosome'],r['Start_Position'],r['ref_allele'],r['mut_allele']) for r in rows})==1001
for r in rows:
 lo,hi=sorted([int(r['target_transcript_start']),int(r['target_transcript_end'])]);assert int(r['target_tss_pos'])==(hi if r['target_transcript_strand']=='-1' else lo)
print('1001 unique alleles and strand-aware frozen transcript coordinates verified.')
for kind in ['cage','noncage']:
 path=F/(kind+'_tracks_tissue_agnostic_medoids.csv')
 assert hashlib.sha256(path.read_bytes()).hexdigest()==m[kind+'_tracks_sha256'],kind
for name,digest in m['code_sha256'].items():
 assert hashlib.sha256((Path(__file__).parent/name).read_bytes()).hexdigest()==digest,name
assert len(m['required_groups'])==4
print('Track files, inference code hashes and four reported groups verified.')
if a.check_inputs:sys.exit(0)
if not a.genome_dir:p.error('--genome-dir is required for inference')
a.out_dir.mkdir(parents=True,exist_ok=True)
cmd=[sys.executable,str(Path(__file__).with_name('run_enformer_tier2_compact_metrics.py')),'--variants_path',str(F/'variants.csv'),'--out_dir',str(a.out_dir),'--cage_tracks_csv',str(F/'cage_tracks_tissue_agnostic_medoids.csv'),'--noncage_tracks_csv',str(F/'noncage_tracks_tissue_agnostic_medoids.csv'),'--genome_chr_dir',str(a.genome_dir),'--run_manifest',str(F/'manifest.json'),'--model_revision',m['model_revision'],'--device','cpu','--cpu_threads','8','--batch_size','1']
if a.focal_only:cmd+=['--candidate_stop','1']
if a.local_files_only:cmd+=['--local_files_only']
subprocess.run(cmd,check=True)
