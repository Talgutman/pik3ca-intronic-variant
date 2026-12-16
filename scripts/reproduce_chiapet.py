"""Recalculate Figure 3A anchor overlaps; optionally select from released BEDPEs.

No loop calling is performed. Optional inputs are the already-released ENCODE
CTCF loop files named ACCESSION.bedpe.gz in --bedpe-dir.
"""
from pathlib import Path
import argparse,gzip,json
import pandas as pd
R=Path(__file__).resolve().parents[1];S=R/'data/figures/fig3';O=R/'results/chromatin';O.mkdir(parents=True,exist_ok=True)
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--bedpe-dir',type=Path);a=p.parse_args()
loops=pd.read_csv(S/'plotted_loops.tsv',sep='\t');context=pd.read_csv(S/'plotted_context_loops.tsv',sep='\t')
CCRE=(179203436,179203598);PROMOTERS={'A549':(179147071,179149372),'MCF-7':(179147083,179149488)}
def overlap(x,y):return max(0,min(x[1],y[1])-max(x[0],y[0]))
for row in loops.itertuples():
 x=(row.start1,row.end1);y=(row.start2,row.end2)
 assert row.chr1==row.chr2=='chr3'
 assert overlap(x,PROMOTERS[row.dataset])==row.promoter_overlap_bp>0
 assert overlap(y,CCRE)==row.exact_ccre_overlap_bp>0
 assert row.start2<=179203523<row.end2
 assert (sum(y)-sum(x))/2==row.loop_span_bp
assert len(loops)==2 and len(context)==14
report={'focused_loops':2,'context_records':14,'overlaps_match':True,'released_BEDPE_selection':'NOT_RUN: original genome-wide BEDPEs are not bundled'}
if a.bedpe_dir:
 selected=[]
 for accession,dataset in [('ENCFF790WGN','A549'),('ENCFF633JWS','MCF-7'),('ENCFF099WJR','MCF-7')]:
  path=a.bedpe_dir/(accession+'.bedpe.gz')
  if not path.is_file():raise FileNotFoundError(f'Missing {path}; public source https://www.encodeproject.org/files/{accession}/')
  source_keys=set()
  with gzip.open(path,'rt') as f:
   for line in f:
    if line.startswith('#'):continue
    fields=line.rstrip('\n').split('\t')
    if len(fields)<6:continue
    try:s1,e1,s2,e2=map(int,[fields[1],fields[2],fields[4],fields[5]])
    except ValueError:continue
    if fields[0]!='chr3' or fields[3]!='chr3':continue
    source_keys.add((s1,e1,s2,e2))
    x,y=(s1,e1),(s2,e2)
    if accession!='ENCFF099WJR' and overlap(x,PROMOTERS[dataset]) and overlap(y,CCRE):
     selected.append(dict(file_accession=accession,start1=s1,end1=e1,start2=s2,end2=e2))
  for row in pd.concat([loops,context]).query('file_accession==@accession').itertuples():
   assert (row.start1,row.end1,row.start2,row.end2) in source_keys,(accession,row)
  del source_keys
 actual=pd.DataFrame(selected);keys=['file_accession','start1','end1','start2','end2']
 pd.testing.assert_frame_equal(actual[keys].sort_values(keys).reset_index(drop=True),loops[keys].sort_values(keys).reset_index(drop=True),check_dtype=False)
 actual.to_csv(O/'selected_chiapet_loops.tsv',sep='\t',index=False)
 report['released_BEDPE_selection']='PASS: focused loops selected by promoter/cCRE overlap; all plotted context records occur in their released files'
loops.to_csv(O/'chiapet_anchor_overlaps.tsv',sep='\t',index=False)
(O/'chiapet_validation.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report))
