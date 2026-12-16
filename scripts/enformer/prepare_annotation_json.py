"""Export frozen transcript coordinates for the fixed inference list (not the full candidate pool)."""
import json,argparse
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out-dir',required=True,type=Path);a=p.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
F=Path(__file__).resolve().parents[2]/'data/processed/enformer/fixed_inputs'
for gene,data in json.loads((F/'frozen_transcripts.json').read_text()).items():(a.out_dir/(gene+'_annotation.json')).write_text(json.dumps(data,indent=2)+'\n')
print('Exported frozen annotations for fixed-list genes; no mutation selection rerun.')
