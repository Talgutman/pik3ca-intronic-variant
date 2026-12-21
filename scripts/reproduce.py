"""Reproduce current figures and verify the reported analyses from bundled inputs."""
from pathlib import Path
import argparse,subprocess,sys,os,json,hashlib
from PIL import Image
R=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--all',action='store_true',help='Also repeat the TGI bootstrap and Hi-C count aggregation; TCGA individual-level analyses require separately authorized inputs.')
parser.add_argument('--strict-pixels',action='store_true',help='Require pixel-identical figures; requires the tested fonts and rendering environment.')
args=parser.parse_args()
subprocess.run([sys.executable,str(R/'scripts/prepare_inputs.py'),'--check-supplementary'],check=True)
env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg',MPLCONFIGDIR=str(R/'results/.mplconfig'))
steps=[]
if args.all:steps+=['reproduce_enformer_joint_test','reproduce_tgi_bootstrap','reproduce_treatment_arms','select_hic_components','reproduce_chromatin','reproduce_chiapet','validate_results']
steps+=['figure1','figure3','figure4','figure5','figureS1','figureS2_S3']
logs=R/'results/logs';logs.mkdir(parents=True,exist_ok=True)
for step in steps:
    print('Running',step,flush=True)
    with (logs/(step+'.log')).open('w') as f:
        result=subprocess.run([sys.executable,str(R/'scripts'/(step+'.py'))],cwd=R,env=env,stdout=f,stderr=subprocess.STDOUT)
    if result.returncode:raise RuntimeError(f'{step} failed; see results/logs/{step}.log')
comparisons=[]
for row in json.loads((R/'checksums/figure_pixels.json').read_text()):
    p=R/'results'/row['file']
    if 'figure2/' in row['file']:
        comparisons.append({'file':row['file'],'status':'skipped_controlled_input','pixel_identical':None,'reason':'Requires separately authorized mutation-linked expression observations.'})
        continue
    image=Image.open(p).convert('RGB')
    equal=hashlib.sha256(image.tobytes()).hexdigest()==row['pixel_sha256']
    comparisons.append({'file':row['file'],'status':'completed','pixel_identical':equal})
    if args.strict_pixels:assert equal,row['file']
(R/'results/figure_regression.json').write_text(json.dumps(comparisons,indent=2))
print('Completed public-input steps. Figure 2 and individual-level TCGA checks require authorized controlled inputs; see docs/CONTROLLED_DATA_ACCESS.md.')
