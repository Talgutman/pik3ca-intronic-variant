"""Reproduce the frozen absolute-correlation medoids and assay subsets."""
from pathlib import Path
import subprocess,sys,json
import pandas as pd
R=Path(__file__).resolve().parents[2];P=R/'data/processed/medoids';O=R/'results/medoids';O.mkdir(parents=True,exist_ok=True)
subprocess.run([sys.executable,str(Path(__file__).with_name('corr_aware_cluster.py')),'--corr',str(P/'corr_spearman.npy'),'--threshold','0.85','--outdir',str(O/'single'),'--use-abs'],check=True)
subprocess.run([sys.executable,str(Path(__file__).with_name('corr_aware_cluster_complete.py')),'--corr',str(P/'corr_spearman.npy'),'--tau','0.85','--single-clusters',str(O/'single/clusters.json'),'--feature-names',str(P/'enformer_feature_names.txt'),'--feature-metadata',str(P/'feature_metadata.csv'),'--outdir',str(O/'complete'),'--label','tau0.85_complete','--use-abs'],check=True)
a=json.loads((O/'complete/clusters.json').read_text());b=json.loads((P/'frozen_clusters.json').read_text())
assert a['clusters']==b['clusters'], 'Frozen cluster membership/medoids differ'
medoids={x['medoid'] for x in a['clusters']};assert len(medoids)==3095
from openpyxl import load_workbook
w=load_workbook(next((R/'data/supplementary').glob('Supplementary_Data_S1_*.xlsx')),read_only=True,data_only=True)
rows=list(w['Retained tracks'].values);t=pd.DataFrame(rows[1:],columns=rows[0]);w.close()
print('Retained track columns:',list(t.columns))
index=next(c for c in t.columns if c in ['track_index','track_index_0based','index'])
assert set(t[index].astype(int))<=medoids
assert t.fig2_track_group.str.contains('CAGE',case=False).sum()==238
assert t.fig2_track_group.str.contains('hist',case=False).sum()==370
(O/'validation.json').write_text(json.dumps({'clusters_and_medoids_match':True,'medoids':3095,'CAGE':238,'promoter_histone':370},indent=2))
print('Frozen 3095 medoids and 238/370 retained assay subsets verified.')
