"""Extract reported regional raw counts from already-downloaded ENCODE .hic files.

Requires hic-straw in a compatible native environment. This command does not
fetch files. Supply ACCESSION.hic files for the frozen selection plus ENCFF591OEH.
"""
from pathlib import Path
import argparse,gzip,csv,math
import pandas as pd
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--hic-dir',required=True,type=Path);p.add_argument('--out',required=True,type=Path);p.add_argument('--accession',help='Extract one component for incremental reproduction');a=p.parse_args()
components=pd.read_csv(R/'data/processed/chromatin/source_components.tsv.gz',sep='\t')
accessions=sorted(set(components.accession)|{'ENCFF591OEH'})
if a.accession:
 if a.accession not in accessions:p.error('Accession is not in the frozen component list')
 accessions=[a.accession]
missing=[acc for acc in accessions if not (a.hic_dir/(acc+'.hic')).is_file()]
if missing:p.error('Missing .hic files: '+', '.join(missing)+'. Sources: https://www.encodeproject.org/files/ACCESSION/')
import hicstraw
START,END,STEP=178990000,179645000,5000
rows=[]
for acc in accessions:
 seen=set()
 for r in hicstraw.straw('observed','NONE',str(a.hic_dir/(acc+'.hic')),f'chr3:{START}:{END}',f'chr3:{START}:{END}','BP',STEP):
  x,y=sorted((int(r.binX),int(r.binY)));v=float(r.counts)
  if START<=x<y<END:
   assert (x-START)%STEP==(y-START)%STEP==0 and math.isfinite(v) and v>=0 and v.is_integer()
   assert (x,y) not in seen;seen.add((x,y));rows.append((acc,x,y,int(v)))
expected=pd.read_csv(R/'data/processed/chromatin/regional_regional_raw_counts.tsv.gz',sep='\t');expected=expected[expected.file_accession.isin(accessions)]
actual=pd.DataFrame(rows,columns=['file_accession','bin1','bin2','raw_contact'])
keys=['file_accession','bin1','bin2']
# Missing sparse zero entries and explicitly stored zeros are equivalent.
pd.testing.assert_frame_equal(actual[actual.raw_contact!=0].sort_values(keys).reset_index(drop=True),expected[expected.raw_contact!=0].sort_values(keys).reset_index(drop=True),check_dtype=False)
a.out.parent.mkdir(parents=True,exist_ok=True);actual.sort_values(keys).to_csv(a.out,sep='\t',index=False)
print(f'{len(accessions)} components match the bundled raw regional counts.')
