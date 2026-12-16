"""Reproduce metadata-only MAPQ-30 component selection from the frozen catalog."""
from pathlib import Path
from collections import defaultdict
import json,gzip
import pandas as pd
R=Path(__file__).resolve().parents[1];O=R/'results/chromatin';O.mkdir(parents=True,exist_ok=True)
with gzip.open(R/'data/provenance/hic_selection_metadata.json.gz','rt') as f:records=json.load(f)
byexp=defaultdict(list)
for r in records:byexp[r['experiment']].append(r)
selected=[]
for exp,rows in sorted(byexp.items()):
 if not any(r['experiment_eligible'] for r in rows):continue
 alltech=set().union(*(set(r['technical_replicates']) for r in rows))
 candidates=[r for r in rows if r['filter_type']=='mapping quality' and r['filter_value']==30 and r['status']=='released']
 assert candidates,exp
 signatures=defaultdict(list)
 for r in candidates:
  if r['technical_replicates']:signatures[frozenset(r['technical_replicates'])].append(r)
 maximal=[s for s in signatures if not any(s<t for t in signatures)]
 assert not any(s&t for i,s in enumerate(maximal) for t in maximal[i+1:]),exp
 assert set().union(*maximal)==alltech,exp
 chosen=[max(signatures[s],key=lambda r:(r['preferred_default'],r['file_size_bytes'],r['accession'])) for s in maximal]
 if not chosen:
  assert any(r['cross_experiment_parents'] for r in candidates),exp
  continue
 seen=set()
 for r in chosen:
  assert r['assembly']=='GRCh38'
  libraries=set(r['libraries'].values())-{''};assert not seen&libraries;seen.update(libraries)
  selected.append(dict(experiment=exp,accession=r['accession']))
actual=pd.DataFrame(selected).sort_values(['experiment','accession']).reset_index(drop=True)
expected=pd.read_csv(R/'data/processed/chromatin/source_components.tsv.gz',sep='\t')[['experiment','accession']].sort_values(['experiment','accession']).reset_index(drop=True)
pd.testing.assert_frame_equal(actual,expected)
actual.to_csv(O/'selected_components.tsv',sep='\t',index=False)
print(f'{len(actual)} components in {actual.experiment.nunique()} experiments match the frozen selection; no focal counts used.')
