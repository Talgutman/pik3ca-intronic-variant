from pathlib import Path
import os,json,hashlib
R=Path(__file__).resolve().parents[1];O=R/'results/figureS1';O.mkdir(parents=True,exist_ok=True)
os.environ['MPLBACKEND']='Agg';os.environ['MPLCONFIGDIR']=str(R/'results/.mplconfig')
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.text import Text
src=R/'data/processed/tcga_expression/cohort_test_details.tsv'
d=pd.read_csv(src,sep='\t');d=d[d.scenario=='main'].sort_values('effect').reset_index(drop=True)
assert len(d)==22 and (d.effect>0).sum()==16
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],'font.size':8,'axes.labelsize':9,'axes.titlesize':9,'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42,'figure.facecolor':'white','axes.facecolor':'white','text.color':'#24313f','axes.labelcolor':'#24313f','xtick.color':'#66717d','ytick.color':'#24313f'})
f,a=plt.subplots(figsize=(6.5,6.8));f.subplots_adjust(left=.18,right=.98,bottom=.115,top=.92)
col=np.where(d.effect>0,'#9f6f5f','#8ca2ad');col=np.where(d.q<.05,'#c76548',col)
a.barh(np.arange(len(d)),d.effect,color=col,height=.68,zorder=3)
a.axvline(0,color='#6e747a',lw=.9,zorder=2);a.grid(axis='x',color='#e2e2e2',lw=.5);a.set_axisbelow(True)
a.set_yticks(np.arange(len(d)),[f'{r.cohort} (n={r.n_carriers})' for r in d.itertuples()]);a.tick_params(axis='y',length=0);a.tick_params(axis='x',width=.6,length=3)
a.set_xlim(-4.05,1.65);a.set_ylim(-.8,21.8)
a.set_xlabel('Median PIK3CA expression difference [log2(normalized count + 1)]\ncarriers − non-carriers',labelpad=8)
a.set_title('Higher median PIK3CA expression in 16 of 22 TCGA cohorts',fontsize=9,weight='bold',pad=14)
for spine in ['top','right','left']:a.spines[spine].set_visible(False)
a.spines['bottom'].set_color('#d8d8d8');a.spines['bottom'].set_linewidth(.7)
for i,r in d.iterrows():
 if r.q<.05:a.text(r.effect+.10,i,f'q = {r.q:.3f}',fontsize=8,va='center')
__import__('gene_labels').italicize_genes(f);__import__('gene_labels').italicize_genes(f);f.canvas.draw();texts=[t for t in f.findobj(Text) if t.get_visible() and t.get_text()];assert min(t.get_fontsize() for t in texts)>=8
for t in texts:
 bb=t.get_window_extent(f.canvas.get_renderer())
 if t in a.get_xticklabels() and not a.get_xlim()[0]<=t.get_position()[0]<=a.get_xlim()[1]:continue
 assert bb.x0>=0 and bb.y0>=0 and bb.x1<=f.bbox.x1 and bb.y1<=f.bbox.y1,(t.get_text(),bb)
for ext in ['png','pdf']:f.savefig(O/f'Supplementary_Figure_S1_readable.{ext}',dpi=300,facecolor='white')
d.to_csv(O/'plotted_cohorts.tsv',sep='\t',index=False)
(O/'typography_and_provenance.json').write_text(json.dumps({'size_inches':[6.5,6.8],'source':str(src),'sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'minimum_font_pt':8,'axis_and_heading_pt':9,'data_changed':False,'texts':[{'text':t.get_text(),'font_pt':t.get_fontsize()} for t in texts]},indent=2))
print(O)
