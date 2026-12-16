"""Animal-level between-clone treatment-response contrasts."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'data/supplementary'
OUT=ROOT/'results/tgi';OUT.mkdir(parents=True,exist_ok=True)
B=200000;SEED=20261021

def read(name):
 from openpyxl import load_workbook
 w=load_workbook(next(SRC.glob('Supplementary_Data_S10_*.xlsx')),data_only=True,read_only=True)
 sheet={'animal_measurements.tsv':'Animal measurements','endpoint_effects.tsv':'Endpoint TGI'}[name]
 rows=list(w[sheet].values);w.close()
 return [{k:('' if v is None else str(v)) for k,v in zip(rows[0],row)} for row in rows[1:]]
def write(name,rows):
 with (OUT/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def holm(rows,key,out):
 prev=0
 for rank,r in enumerate(sorted(rows,key=lambda x:x[key])):
  prev=max(prev,min(1,r[key]*(len(rows)-rank)));r[out]=prev

def estimate(means,variances,scale):
 # Order: WT vehicle, WT treated, Mut vehicle, Mut treated.
 wc,wt,mc,mt=means
 if scale=='TGI':
  est=100*(wt/wc-mt/mc)
  grad=np.array([-100*wt/wc**2,100/wc,100*mt/mc**2,-100/mc])
 else:
  est=(mc-mt)-(wc-wt)
  grad=np.array([-1,1,1,-1])
  if np.ndim(means)>1:grad=grad[:,None]
 return est,np.sqrt(np.sum(grad**2*variances,axis=0))

def main():

 data=[r for r in read('animal_measurements.tsv') if r['study'] in ['efficacy_WT20','efficacy_Mut61'] and r['phase']=='efficacy' and r['day']=='21']
 assert len(data)==60
 assert len({r['animal_uid'] for r in data})==60
 assert all(np.isclose(float(r['volume_mm3']),.5*float(r['long_mm'])*float(r['short_mm'])**2) for r in data)
 rng=np.random.default_rng(SEED);arms={};boots={};summary=[]
 for clone in ['WT20','Mut61']:
  for group in range(1,6):
   rs=sorted([r for r in data if r['clone']==clone and int(r['group'])==group],key=lambda r:r['animal_uid'])
   assert len(rs)==6
   x=np.array([float(r['volume_change_mm3']) for r in rs])
   baseline=np.array([float(r['baseline_volume_mm3']) for r in rs]);endpoint=np.array([float(r['volume_mm3']) for r in rs])
   assert np.allclose(x,endpoint-baseline)
   arms[(clone,group)]=x
   draws=x[rng.integers(0,6,(B,6))]
   boots[(clone,group)]=(draws.mean(axis=1),draws.var(axis=1,ddof=1)/6)
   summary.append(dict(clone=clone,group=group,n=6,baseline_mean_mm3=float(baseline.mean()),day21_mean_mm3=float(endpoint.mean()),change_mean_mm3=float(x.mean()),change_sem_mm3=float(x.std(ddof=1)/np.sqrt(6))))
 out=[]
 endpoint_rows=read('endpoint_effects.tsv')
 for group in [2,3,4,5]:
  drug='Alpelisib' if group in [2,3] else 'Copanlisib';dose={2:20,3:50,4:3,5:10}[group]
  keys=[('WT20',1),('WT20',group),('Mut61',1),('Mut61',group)]
  x=[arms[k] for k in keys];means=np.array([a.mean() for a in x]);var=np.array([a.var(ddof=1)/len(a) for a in x])
  bm=np.array([boots[k][0] for k in keys]);bv=np.array([boots[k][1] for k in keys])
  tg_w=100*(1-means[1]/means[0]);tg_m=100*(1-means[3]/means[2])
  for clone,expected in [('WT20',tg_w),('Mut61',tg_m)]:
   r=next(r for r in endpoint_rows if r['clone']==clone and int(r['group'])==group and int(r['day'])==21)
   assert np.isclose(expected,float(r['tgi_paired_baseline_pct']),rtol=0,atol=1e-10)
  for scale in ['TGI','absolute_volume_change']:
   est,se=estimate(means,var,scale);be,bse=estimate(bm,bv,scale)
   good=np.isfinite(be)&np.isfinite(bse)&(bse>0)
   if scale=='TGI':good&=(bm[0]>0)&(bm[2]>0)
   assert good.all(),'Bootstrap degeneracy: inspect before proceeding'
   centered=(be[good]-est)/bse[good];obs=est/se
   p=(1+np.sum(np.abs(centered)>=abs(obs)))/(len(centered)+1)
   q=np.quantile(abs(centered),.95);lo=est-q*se;hi=est+q*se
   percentile=np.quantile(be[good],[.025,.975])
   out.append(dict(drug=drug,dose_mg_kg=dose,group=group,scale=scale,role='primary' if group in [3,5] and scale=='TGI' else 'sensitivity',WT_TGI_pct=float(tg_w),Mut_TGI_pct=float(tg_m),difference_Mut_minus_WT=float(est),standard_error=float(se),ci95_low=float(lo),ci95_high=float(hi),percentile_ci95_low=float(percentile[0]),percentile_ci95_high=float(percentile[1]),p_bootstrap_two_sided=float(p),p_holm_four='',bootstrap_valid=int(good.sum()),p_monte_carlo_se=float(np.sqrt(p*(1-p)/(B+1)))))
 for scale in ['TGI','absolute_volume_change']:
  rs=[r for r in out if r['scale']==scale]
  holm(rs,'p_bootstrap_two_sided','p_holm_four')
 write('response_contrasts.tsv',out);write('day21_arm_summary.tsv',summary);write('animal_day21_source.tsv',data)
 checks={'n_animals':len(data),'n_arms':len(arms),'n_per_arm':6,'paired_changes_verified':True,'existing_TGI_reproduced':True,'all_bootstrap_replicates_valid':True,'shared_vehicle_resamples_across_drugs':True,'bootstrap_replicates':B,'seed':SEED}
 (OUT/'validation.json').write_text(json.dumps(checks,indent=2))
 for r in out:
  if r['group'] in [3,5]:print(json.dumps(r))
if __name__=='__main__':
 main()
 import pandas as pd
 from openpyxl import load_workbook
 w=load_workbook(next(SRC.glob('Supplementary_Data_S10_*.xlsx')),data_only=True,read_only=True)
 rr=list(w['Response contrasts'].values);w.close();expected=pd.DataFrame(rr[1:],columns=rr[0])
 actual=pd.read_csv(OUT/'response_contrasts.tsv',sep='\t')
 for key in ['difference_Mut_minus_WT','standard_error','p_bootstrap_two_sided','p_holm_four']:
  assert np.allclose(actual[key],expected[key],equal_nan=True),(key,actual[key],expected[key])
 print('All eight TGI/absolute-growth contrasts match the frozen results.')

