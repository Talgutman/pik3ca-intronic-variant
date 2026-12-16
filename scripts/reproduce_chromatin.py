"""Recombine selected Hi-C files and reproduce coverage QC and biosample summaries."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from openpyxl import load_workbook
R=Path(__file__).resolve().parents[1];P=R/'data/processed/chromatin'
O=R/'results/chromatin';O.mkdir(parents=True,exist_ok=True)
components=pd.read_csv(P/'source_components.tsv.gz',sep='\t').fillna('')
raw=pd.read_csv(P/'regional_regional_raw_counts.tsv.gz',sep='\t')
assert (components.MAPQ==30).all() and (components.assembly=='GRCh38').all()
for exp,g in components.groupby('experiment'):
    for key in ['libraries','technical_replicates']:
        entries=[x for v in g[key] for x in str(v).split('|') if x]
        assert len(entries)==len(set(entries)),(exp,key)
assert set(components.accession)<=set(raw.file_accession)
dist=raw[raw.bin2-raw.bin1==55000]
merged=components[['experiment','accession']].merge(dist,left_on='accession',right_on='file_accession')
counts=merged.groupby(['experiment','bin1','bin2']).raw_contact.sum()
pairs=[(x,x+55000) for x in range(178990000,179645000-55000,5000)]
assert len(pairs)==120
rows=[]
for exp in sorted(components.experiment.unique()):
    values=np.array([counts.get((exp,x,y),0) for x,y in pairs]);fi=pairs.index((179145000,179200000));focal=values[fi];nonfocal=np.delete(values,fi)
    rows.append(dict(dataset_accession=exp,focal_raw_contact=focal,focal_empirical_p_one_sided=(1+(nonfocal>=focal).sum())/120,same_distance_background_sum=values.sum(),same_distance_background_excluding_focal_mean=nonfocal.mean(),same_distance_background_excluding_focal_nonzero_n=(nonfocal>0).sum(),focal_over_same_distance_mean=focal/values.mean() if values.mean() else np.nan,passes_primary_QC=nonfocal.mean()>=.1 and (nonfocal>0).sum()>=10,passes_stringent_QC=nonfocal.mean()>=.5 and (nonfocal>0).sum()>=20))
calc=pd.DataFrame(rows);stored=pd.read_csv(P/'experiment_qc.tsv.gz',sep='\t');m=calc.merge(stored,on='dataset_accession',suffixes=('_calc','_stored'))
assert len(m)==len(calc)==len(stored)
for key in calc.columns.drop('dataset_accession'):
    assert np.allclose(m[key+'_calc'],m[key+'_stored'],equal_nan=True),(key,m.loc[~np.isclose(m[key+'_calc'],m[key+'_stored'],equal_nan=True),'dataset_accession'].tolist())
calc.to_csv(O/'experiment_results.tsv',sep='\t',index=False)
eligible=calc[calc.passes_primary_QC].merge(stored[['dataset_accession','biosample_group']],on='dataset_accession')
groups=eligible.groupby('biosample_group').focal_over_same_distance_mean.agg(['count','median']).reset_index()
w=load_workbook(next((R/'data/supplementary').glob('Supplementary_Data_S2_*.xlsx')),data_only=True,read_only=True)
rr=list(w['Biosample groups'].values);w.close();s=pd.DataFrame(rr[1:],columns=rr[0]);g=groups.merge(s,on='biosample_group')
assert len(g)==194 and np.allclose(g['median'],g.median_fold_enrichment) and np.allclose(g['count'],g.experiment_count)
groups.to_csv(O/'biosample_groups.tsv',sep='\t',index=False)
(O/'validation.json').write_text(json.dumps({'experiments':len(calc),'retained_experiments':len(eligible),'biosample_groups':len(groups),'above_background':int((groups['median']>1).sum()),'matches_frozen_results':True},indent=2))
print('Hi-C recombination, coverage QC and 194 biosample summaries match.')

focused=pd.read_csv(P/'focused_test_details.tsv',sep='\t')
f=focused.merge(calc,left_on='experiment',right_on='dataset_accession',validate='one_to_one')
p=f.focal_empirical_p_one_sided.to_numpy();ix=np.argsort(p);q=np.empty(len(p));q[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
assert len(f)==3 and np.allclose(p,f.local_rank_p) and np.allclose(q,f.BH_adjusted_p_three_focused_tests)
f['recomputed_BH']=q
f.to_csv(O/'focused_tests.tsv',sep='\t',index=False)
print('All experiment-level local-rank P values and focused three-test BH correction match.')

# Reproduce all five reported sensitivity scenarios from the same component counts.
scenario_sources={
 'Primary':stored.copy(),
 'Stringent coverage':stored[stored.passes_stringent_QC.astype(bool)].copy(),
 'K562 experiment excluded':stored[stored.dataset_accession!='ENCSR539AWO'].copy(),
 'ENCODE audit clean':stored[stored.encode_quality_audit_clean.astype(bool)].copy(),
}
k=stored[stored.dataset_accession=='ENCSR539AWO'].iloc[0]
accessions=components[components.experiment=='ENCSR539AWO'].accession.tolist()
assert 'ENCFF815TFB' in accessions
accessions=[('ENCFF591OEH' if x=='ENCFF815TFB' else x) for x in accessions]
kv=dist[dist.file_accession.isin(accessions)].groupby(['bin1','bin2']).raw_contact.sum()
values=np.array([kv.get(pair,0) for pair in pairs]);fi=pairs.index((179145000,179200000));nf=np.delete(values,fi)
alt=stored.copy();mask=alt.dataset_accession=='ENCSR539AWO'
alt.loc[mask,'focal_over_same_distance_mean']=values[fi]/values.mean()
alt.loc[mask,'passes_primary_QC']=int(nf.mean()>=.1 and (nf>0).sum()>=10)
scenario_sources['K562 alternative file']=alt
summary=[];group_rows=[]
for analysis,source in scenario_sources.items():
 eligible=source[source.passes_primary_QC.astype(bool)]
 grouped=eligible.groupby('biosample_group').agg(experiment_count=('dataset_accession','size'),median_fold_enrichment=('focal_over_same_distance_mean','median'),broad_tissue=('broad_tissue','first')).reset_index()
 for population,tissue in [('biosample_groups',None),('lung','Lung'),('breast_mammary','Breast / mammary')]:
  g=grouped if tissue is None else grouped[grouped.broad_tissue==tissue];v=g.median_fold_enrichment
  summary.append(dict(analysis=analysis,population=population,total_experiments_retained=len(eligible),n=len(v),above_one=int((v>1).sum()),percent_above_one=100*(v>1).mean(),median_enrichment=v.median()))
 if analysis!='Primary':
  group_rows.extend(grouped.drop(columns='broad_tissue').assign(analysis=analysis).to_dict('records'))
summary=pd.DataFrame(summary);expected=pd.read_csv(P/'sensitivity_summary_details.tsv',sep='\t')
m=summary.merge(expected,on=['analysis','population'],suffixes=('_calc','_stored'),validate='one_to_one');assert len(m)==15
for key in summary.columns.drop(['analysis','population']):assert np.allclose(m[key+'_calc'],m[key+'_stored']),key
actual=pd.DataFrame(group_rows);expected=pd.read_csv(P/'sensitivity_group_results.tsv.gz',sep='\t')
m=actual.merge(expected,on=['analysis','biosample_group'],suffixes=('_calc','_stored'),validate='one_to_one');assert len(m)==len(actual)==len(expected)==722
for key in ['experiment_count','median_fold_enrichment']:assert np.allclose(m[key+'_calc'],m[key+'_stored']),key
summary.to_csv(O/'sensitivity_summary.tsv',sep='\t',index=False)
actual.to_csv(O/'sensitivity_groups.tsv',sep='\t',index=False)
print('All 15 sensitivity summaries and 722 supporting biosample-group results match.')
