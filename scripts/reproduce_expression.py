"""Repeat specimen selection, directional tests, BH and Fisher combinations."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
from scipy.stats import combine_pvalues
from expression_tests import selection,analyze
from expression_statistics import bh

R=Path(__file__).resolve().parents[1]
P=R/'data/processed';O=R/'results/expression';O.mkdir(parents=True,exist_ok=True)
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--cohorts',nargs='*',help='Optional subset for a smoke run; BH then applies only to that subset.')
args=parser.parse_args()
audit=pd.read_csv(P/'tcga_expression/specimen_audit.tsv.gz',sep='\t',dtype=str).fillna('')
# The consolidated table stores sample-type codes numerically; restore the
# two-character TCGA code before checking it against the full RNA barcode.
audit['sample_type']=audit.sample_type.str.zfill(2)
eligible=audit[audit.in_eligible_selection_audit=='1'].to_dict('records')
selected,ledger=selection(eligible)
expected=audit[audit.in_analyzed_population=='1']
assert {(r['patient'],r['rna_aliquots']) for r in selected}==set(zip(expected.patient,expected.rna_aliquots))
assert len(selected)==7853
pd.DataFrame(ledger).to_csv(O/'selection_audit.tsv',sep='\t',index=False)
results=[]
for adjusted in [False,True]:
    rr=[]
    for cohort in sorted({r['cohort'] for r in selected}):
        if args.cohorts and cohort not in args.cohorts:continue
        row=analyze([r for r in selected if r['cohort']==cohort],adjusted,cohort)
        rr.append(row);print(row['scenario'],cohort,row['p'],flush=True)
    bh(rr);results.extend(rr)
pd.DataFrame(results).to_csv(O/'cohort_results.tsv',sep='\t',index=False)
combined=[]
for scenario in ['main','sample_type_adjusted']:
    for subset in ['all_evaluable','excluding_BRCA_LUSC']:
        rr=[r for r in results if r['scenario']==scenario and r['p']!='' and (subset=='all_evaluable' or r['cohort'] not in ['BRCA','LUSC'])]
        if not rr:continue
        stat,p=combine_pvalues([r['p'] for r in rr])
        combined.append(dict(scenario=scenario,selection=subset,n_cohorts=len(rr),statistic=float(stat),p=float(p)))
pd.DataFrame(combined).to_csv(O/'combined_results.tsv',sep='\t',index=False)
stored=pd.read_csv(P/'tcga_expression/cohort_test_details.tsv',sep='\t')
for r in results:
    s=stored[(stored.scenario==r['scenario'])&(stored.cohort==r['cohort'])].iloc[0]
    for key in ['effect','p','n_null','exceedances']:assert np.isclose(r[key],s[key]),(r['cohort'],key,r[key],s[key])
    if not args.cohorts:assert np.isclose(r['q'],s.q)
# Restricted comparison uses the same selected specimens and original random seeds.
annotations=pd.read_csv(P/'tcga_comutation/patient_annotations.tsv.gz',sep='\t',dtype={'sample_type':str})
restricted=[]
for cohort in ['BRCA','LUSC']:
    ids=set(annotations.loc[(annotations.cohort==cohort)&(annotations.in_restricted_comparison==1),'patient'])
    rr=[r for r in selected if r['cohort']==cohort and r['patient'] in ids]
    row=analyze(rr,False,'restricted_'+cohort);row['cohort']=cohort
    restricted.append(row)
bh(restricted)
pd.DataFrame(restricted).to_csv(O/'restricted_results.tsv',sep='\t',index=False)
stored=pd.read_csv(P/'tcga_comutation/restricted_test_details.tsv',sep='\t')
for r in restricted:
    s=stored[stored.cohort==r['cohort']].iloc[0]
    for key in ['effect','p','q','n_carriers','n_comparators']:assert np.isclose(r[key],s[key]),(r['cohort'],key,r[key],s[key])
(O/'validation.json').write_text(json.dumps({'selected_patients':len(selected),'cohort_tests':len(results),'subset':args.cohorts,'restricted_tests':2,'matches_frozen_results':True},indent=2))
print('Expression results match the frozen manuscript analysis.')
