from pathlib import Path
import json
import argparse
import pandas as pd
import numpy as np
from scipy.stats import combine_pvalues
from itertools import combinations
from openpyxl import load_workbook
R=Path(__file__).resolve().parents[1];O=R/'results/validation';O.mkdir(parents=True,exist_ok=True)
parser=argparse.ArgumentParser(description='Validate public aggregate and experimental results; optionally require controlled specimen inputs.')
parser.add_argument('--require-controlled', action='store_true')
args=parser.parse_args()
repo=R/'data/processed';checks=[]
def ck(name,ok,details):checks.append({'check':name,'status':'PASS' if bool(ok) else 'FAIL','details':str(details)})
def book(i,sheet):
 p=next((R/'data/supplementary').glob(f'Supplementary_Data_S{i}_*.xlsx'))
 w=load_workbook(p,data_only=True,read_only=True);rows=list(w[sheet].values);w.close()
 return pd.DataFrame(rows[1:],columns=rows[0]).dropna(how='all')
def read(p):return pd.read_csv(p,sep='\t')
def bh(p):
 p=np.array(p);ix=np.argsort(p);out=np.empty(len(p));out[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return out
# Expression count/effect and deterministic P/q reconciliation
co=read(repo/'tcga_expression/cohort_test_details.tsv')
controlled=repo/'tcga_expression/specimen_audit.tsv.gz'
if args.require_controlled and not controlled.exists():
 raise FileNotFoundError('Authorized specimen input required: '+str(controlled))
chosen=None
if controlled.exists():
 spec=read(controlled);chosen=spec[spec.in_analyzed_population==1]
 ck('Expression selected population',len(chosen)==7853 and not chosen.patient.duplicated().any(),f'{len(chosen)} specimens/patients; {chosen.cohort.nunique()} cohorts')
else:
 checks.append({'check':'Controlled specimen selection and individual expression checks','status':'NOT_RUN','details':'Authorized specimen input is absent; public aggregate checks still run.'})
for scenario,g in co.groupby('scenario'):
 ck(scenario+' BH',np.allclose(bh(g.p),g.q),'recomputed from full precision P values')
 ck(scenario+' permutation counts',np.allclose(g.p,np.where(g.method=='exact',g.exceedances/g.n_null,(g.exceedances+1)/(g.n_null+1))),'exact/Monte Carlo denominators as described')
 if scenario=='main' and chosen is not None:
  for row in g.itertuples():
   x=chosen[chosen.cohort==row.cohort];a=x[x.carrier==1].expression;c=x[x.carrier==0].expression
   ck('Expression '+row.cohort,len(a)==row.n_carriers and len(c)==row.n_comparators and np.isclose(a.median()-c.median(),row.effect),f'{len(a)}/{len(c)}; delta={a.median()-c.median():.6g}; q={row.q:.8g}')
for r in read(repo/'tcga_expression/combined_test_details.tsv').itertuples():
 g=co[(co.scenario==r.scenario)&co.cohort.isin(r.cohorts.split(';'))];stat,p=combine_pvalues(g.p)
 ck('Fisher '+r.scenario+' '+r.selection,np.isclose(p,r.p) and np.isclose(stat,r.statistic) and (g.effect>0).sum()==r.higher,f'P={p}; positive={r.higher}/{len(g)}')
x=read(repo/'tcga_comutation/restricted_test_details.tsv');ck('Additional-variant sensitivity q',np.allclose(bh(x.p),x.q),x[['cohort','n_carriers','n_comparators','effect','q']].to_dict('records'))
# all CTG workbooks rederive from raw luminescence
for i in [4,7,8,9]:
 raw=book(i,'Individual measurements');summ=book(i,'Time course');keys=['assay','clone','condition'];base=raw[raw.day==0].groupby(keys).luminescence.mean()
 raw['calc']=raw.apply(lambda r:r.luminescence/base.loc[tuple(r[k] for k in keys)],axis=1)
 ck(f'S{i} CTG raw normalization',np.allclose(raw.calc,raw.normalized_ctg),'own-clone/condition D0 denominator')
 agg=raw.groupby(keys+['day']).calc.agg(['count','mean','std','sem']).reset_index();m=agg.merge(summ,on=keys+['day'],suffixes=('_calc','_stored'))
 ck(f'S{i} CTG summary',np.allclose(m['mean_calc'],m['mean_stored']) and np.allclose(m['sem_calc'],m['sem_stored']) and np.allclose(m['std'],m.sd) and np.allclose(m['count'],m.n_wells),f'{len(m)} groups')
 if i!=4:
  ep=book(i,'Endpoint reductions');ck(f'S{i} endpoint reductions',np.allclose(ep.reduction_percent,100*(1-ep.treated_fold/ep.control_fold)),ep[['clone','condition','reduction_percent']].to_dict('records'))
# qPCR
raw=book(3,'Raw Cq');g=raw.groupby(['target','source_sample']).cq.agg(['mean','sem']);mins=g['mean'].groupby('target').min()
for sample,clone in [('WT20','WT'),('Homocigote 61','Mut')]:
 v=2**(mins['PIK3CA']-g.loc[('PIK3CA',sample),'mean']-mins['PPIA']+g.loc[('PPIA',sample),'mean']);se=v*np.log(2)*np.hypot(g.loc[('PIK3CA',sample),'sem'],g.loc[('PPIA',sample),'sem']);stored=book(3,'Normalization').query('clone==@clone').iloc[0]
 ck('Clone qPCR '+clone,np.isclose(v,stored.relative_expression) and np.isclose(se,stored.propagated_sem),f'{v} +/-{se}')
k=book(6,'Knockdown summary')
for dose in [.03,10]:
 g=k[k.concentration_nM==dose].set_index('condition');v=100*(1-g.loc['PIK3CA DsiRNA','mean_relative_expression']/g.loc['Control DsiRNA','mean_relative_expression']);ck('Knockdown qPCR '+str(dose),np.isclose(v,g.loc['PIK3CA DsiRNA','reduction_vs_control_pct']),v)
# Xenograft growth and treatment: recompute caliper volumes, group summaries, AUC and exact P
raw=book(5,'Animal measurements');ck('Untreated caliper volume',np.allclose(raw.tumor_volume_mm3,.5*raw.long_mm*raw.short_mm**2),'432 measurements')
for row in book(5,'Growth comparisons').itertuples():
 g=raw[(raw.study==row.study)&(raw.inoculum_million==row.inoculum_million)];av=[]
 for (clone,animal),a in g.groupby(['clone','animal_number']):
  a=a.sort_values('day_after_implantation');av.append((clone,np.trapezoid(a.tumor_volume_mm3,a.day_after_implantation)/(a.day_after_implantation.max()-a.day_after_implantation.min())))
 vals=np.array([v for _,v in av]);obs=np.mean([v for c,v in av if c=='Mut61'])-np.mean([v for c,v in av if c=='WT20']);ex=0
 for idx in combinations(range(12),6):
  mask=np.zeros(12,dtype=bool);mask[list(idx)]=True;ex+=abs(vals[mask].mean()-vals[~mask].mean())>=abs(obs)-1e-8
 p=ex/924;end=g[g.day_after_implantation==row.last_day].groupby('clone').tumor_volume_mm3.mean();ratio=end['Mut61']/end['WT20']
 ck(f'Untreated xenografts {row.study} {row.inoculum_million}',np.isclose(obs,row.difference_time_average_mm3) and np.isclose(p,row.permutation_p) and np.isclose(3*p,row.holm_p) and np.isclose(ratio,row.last_ratio_mut_over_wt),f'ratio={ratio}; P={p}; Holm={3*p}')
raw=book(10,'Animal measurements');ck('Treatment caliper volume',np.allclose(raw.volume_mm3,.5*raw.long_mm*raw.short_mm**2,equal_nan=True),'540 observations')
summ=book(10,'Time course');agg=raw.groupby(['study','group','day']).volume_mm3.agg(['count','mean','sem']).reset_index();m=agg.merge(summ,on=['study','group','day']);ck('Treatment time course',np.allclose(m['mean'],m.volume_mm3_mean) and np.allclose(m['sem'],m.volume_mm3_sem) and np.allclose(m['count'],m.volume_mm3_n),'90 groups')
ep=book(10,'Endpoint TGI')
for row in ep.itertuples():
 t=raw[(raw.study==row.study)&(raw.group==row.group)&(raw.day==row.day)];c=raw[(raw.study==row.study)&(raw.group==row.control_group)&(raw.day==row.day)];v=100*(1-t.volume_change_mm3.mean()/c.volume_change_mm3.mean());ck(f'TGI {row.clone} {row.treatment} {row.dose_mg_kg} day{row.day}',np.isclose(v,row.tgi_paired_baseline_pct),v)
contr=book(10,'Response contrasts');family=contr[contr.scale=='TGI'].copy()
p=family.p_bootstrap_two_sided.to_numpy();ix=np.argsort(p);q=np.empty(len(p));q[ix]=np.minimum(1,np.maximum.accumulate(p[ix]*np.arange(len(p),0,-1)))
ck('Four-dose TGI contrasts/Holm',len(p)==4 and np.allclose(q,family.p_holm_four) and np.allclose(family.Mut_TGI_pct-family.WT_TGI_pct,family.difference_Mut_minus_WT),family[['drug','dose_mg_kg','difference_Mut_minus_WT','p_holm_four']].to_dict('records'))
# Chromatin
f=read(repo/'chromatin/focused_test_details.tsv');ck('Focused Hi-C enrichments/BH',np.allclose(120*f.focal_count/f.background_sum,f.fold_enrichment) and np.allclose(bh(f.local_rank_p),f.BH_adjusted_p_three_focused_tests),f.to_dict('records'))
g=book(2,'Biosample groups');ck('Chromatin catalog',len(g)==194 and (g.median_fold_enrichment>1).sum()==173 and g.experiment_count.sum()==333,f'median={g.median_fold_enrichment.median()}')
for tissue,n,above in [('Lung',10,9),('Breast / mammary',7,7)]:
 x=g[g.broad_tissue==tissue];ck('Contact tissue '+tissue,len(x)==n and (x.median_fold_enrichment>1).sum()==above,f'{len(x)}; above={(x.median_fold_enrichment>1).sum()}')
# Enformer track counts and null P
tracks=book(1,'Retained tracks');fs=read(repo/'enformer/focal_test_details.tsv');null=read(repo/'enformer/null_distribution_source.tsv.gz')
for row in fs.itertuples():
 t=tracks[tracks.fig2_track_group.str.contains('CAGE' if row.family_label=='CAGE' else 'hist',case=False)]
 if row.cohort=='cancer_tracks':t=t[t.cancer_track=='yes']
 ck('Track count '+row.family_label+' '+row.cohort,len(t)==row.focal_n_tracks,len(t))
 nn=null[(null.cohort==row.cohort)&null.family.str.contains('CAGE' if row.family_label=='CAGE' else 'hist',case=False)]
 if len(nn):
  v=(1+(nn.median_delta>=row.focal_value).sum())/(len(nn)+1);ck('Enformer null '+row.family_label+' '+row.cohort,np.isclose(v,row.empirical_p_high_plus1),f'n={len(nn)}; P={v}; scale={nn.scale.unique()}')
 else:ck('Enformer null '+row.family_label+' '+row.cohort,False,'Not included in repository staging null-distribution file; needs release inventory follow-up')

(O/'checks.json').write_text(json.dumps(checks,indent=2,default=str))
pd.DataFrame(checks).to_csv(O/'checks.tsv',sep='\t',index=False)
failed=[r for r in checks if r['status']=='FAIL']
print(f"{sum(r['status']=='PASS' for r in checks)} passed; {len(failed)} failed; {sum(r['status']=='NOT_RUN' for r in checks)} not run")
assert not failed,failed
