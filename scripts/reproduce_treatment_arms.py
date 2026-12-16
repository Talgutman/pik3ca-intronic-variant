"""Reproduce the eight day-21 active-treatment versus vehicle comparisons."""
from pathlib import Path
import itertools,json
import numpy as np
import pandas as pd
from openpyxl import load_workbook
R=Path(__file__).resolve().parents[1];O=R/'results/tgi';O.mkdir(parents=True,exist_ok=True)
w=load_workbook(next((R/'data/supplementary').glob('Supplementary_Data_S10_*.xlsx')),read_only=True,data_only=True)
def sheet(n):
 rows=list(w[n].values);return pd.DataFrame(rows[1:],columns=rows[0])
d=sheet('Animal measurements');expected=sheet('Endpoint TGI');w.close()
d=d[(d.phase=='efficacy')&(d.day==21)]
assert len(d)==60 and d.animal_uid.nunique()==60
rng=np.random.default_rng(20261020);rows=[]
# Preserve the original study/group/animal order for the frozen bootstrap draws.
for study in sorted(d.study.unique()):
 for group in [2,3,4,5]:
  arms=[d[(d.study==study)&(d.group==g)].volume_change_mm3.to_numpy(dtype=float) for g in [group,1]]
  a,b=arms;assert len(a)==len(b)==6
  vals=np.concatenate(arms);observed=a.mean()-b.mean();total=vals.sum();exceed=0;count=0
  for ix in itertools.combinations(range(12),6):
   sa=sum(vals[i] for i in ix);diff=sa/6-(total-sa)/6
   exceed+=abs(diff)>=abs(observed)-1e-9;count+=1
  ma=a[rng.integers(0,6,(20000,6))].mean(axis=1);mb=b[rng.integers(0,6,(20000,6))].mean(axis=1)
  valid=mb>0;ci=np.percentile(100*(1-ma[valid]/mb[valid]),[2.5,97.5])
  rows.append(dict(study=study,group=group,day=21,p_exact_two_sided=exceed/count,permutation_count=count,bootstrap_valid_draws=int(valid.sum()),tgi_ci95_low=ci[0],tgi_ci95_high=ci[1],tgi_paired_baseline_pct=100*(1-a.mean()/b.mean())))
prev=0
for i,row in enumerate(sorted(rows,key=lambda x:x['p_exact_two_sided'])):
 prev=max(prev,min(1,row['p_exact_two_sided']*(8-i)));row['p_holm_eight_comparisons']=prev
actual=pd.DataFrame(rows);m=actual.merge(expected,on=['study','group','day'],suffixes=('_calc','_stored'),validate='one_to_one');assert len(m)==8
for key in actual.columns.drop(['study','group','day']):
 assert np.allclose(m[key+'_calc'].astype(float),m[key+'_stored'].astype(float),rtol=1e-10,atol=1e-10),key
actual.to_csv(O/'day21_active_vs_vehicle.tsv',sep='\t',index=False)
(O/'arm_validation.json').write_text(json.dumps({'comparisons':8,'permutations_each':924,'bootstrap_resamples':20000,'seed':20261020,'matches_frozen_results':True},indent=2)+'\n')
print('All eight exact tests, eight-test Holm values and 20,000-resample TGI intervals match.')
