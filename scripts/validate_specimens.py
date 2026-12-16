"""Check specimen identity and PIK3CA variant assignments in released audit tables."""
from pathlib import Path
import json
import pandas as pd
R=Path(__file__).resolve().parents[1];P=R/'data/processed'
a=pd.read_csv(P/'tcga_expression/specimen_audit.tsv.gz',sep='\t',dtype=str).fillna('')
selected=a[a.in_analyzed_population=='1'];assert len(selected)==7853 and not selected.patient.duplicated().any()
for row in selected.itertuples():
    assert row.n_rna_aliquots=='1' and row.inclusion=='included'
    assert not row.exclusion_or_hold_reasons and not row.rna_quality_categories
    assert row.patient==row.rna_aliquots[:12]
    assert row.sample_type.zfill(2)==row.rna_aliquots[13:15]
    assert row.same_sample_vial_dna
    assert all(d[:16]==row.rna_aliquots[:16] for d in row.same_sample_vial_dna.split(';'))
v=pd.read_csv(P/'tcga_comutation/specimen_matched_variants.tsv.gz',sep='\t',dtype=str).fillna('')
annotations=pd.read_csv(P/'tcga_comutation/patient_annotations.tsv.gz',sep='\t',dtype=str).fillna('')
for row in v.itertuples():
    assert all(d[:16]==row.patient_rna_aliquot[:16] for d in row.dna_aliquots.split(';'))
    assert row.patient==row.patient_rna_aliquot[:12]
    assert set(row.dna_aliquots.split(';'))<=set(row.patient_matched_dna_aliquots.split(';'))
assert not v[['patient','event']].duplicated().any()
for row in annotations.itertuples():
    vv=v[v.patient==row.patient];other=vv[vv.is_focal=='0']
    assert len(vv)==int(row.n_distinct_pik3ca_events)
    assert len(other)==int(row.n_other_pik3ca_events)
    assert int((vv.is_focal=='1').any())==int(row.focal_carrier)
    assert (len(other)==0)==bool(int(row.in_restricted_comparison))
    s=selected[selected.patient==row.patient].iloc[0]
    assert row.rna_aliquot==s.rna_aliquots and float(row.expression)==float(s.expression)
o=R/'results/validation';o.mkdir(parents=True,exist_ok=True)
(o/'specimen_checks.json').write_text(json.dumps({'selected_specimens':len(selected),'variant_records':len(v),'annotated_patients':len(annotations),'same_specimen_checks':'PASS'},indent=2))
print('Specimen and co-mutation matching checks passed.')
