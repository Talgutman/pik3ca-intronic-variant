from pathlib import Path
import os,json,hashlib
R=Path(__file__).resolve().parents[1];O=R/'results';S=R/'data/supplementary'
os.environ['MPLBACKEND']='Agg';os.environ['MPLCONFIGDIR']=str(R/'results/.mplconfig')
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.text import Text
from openpyxl import load_workbook
sources={}
def read(i,sheet):
 p=next(S.glob(f'Supplementary_Data_S{i}_*.xlsx'));sources[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();w=load_workbook(p,data_only=True,read_only=True);rows=list(w[sheet].values);w.close();return pd.DataFrame(rows[1:],columns=rows[0])
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],'font.size':8,'axes.labelsize':9,'axes.titlesize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'pdf.fonttype':42,'figure.facecolor':'white','axes.facecolor':'white','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b9b2a7','text.color':'#24313f','axes.labelcolor':'#24313f','xtick.color':'#66717d','ytick.color':'#66717d'})
def style(a):a.grid(axis='y',color='#e2e2e2',lw=.5);a.set_axisbelow(True);a.tick_params(width=.6,length=3)
def save(f,n,data):
 from gene_labels import italicize_genes
 italicize_genes(f)
 o=O/f'figureS{n}';o.mkdir(parents=True,exist_ok=True);f.canvas.draw();texts=[t for t in f.findobj(Text) if t.get_visible() and t.get_text()];assert min(t.get_fontsize() for t in texts)>=8
 excluded=set()
 for a in f.axes:
  for t in a.get_xticklabels():
   if not a.get_xlim()[0]<=t.get_position()[0]<=a.get_xlim()[1]:excluded.add(t)
  for t in a.get_yticklabels():
   if not a.get_ylim()[0]<=t.get_position()[1]<=a.get_ylim()[1]:excluded.add(t)
 for t in texts:
  if t in excluded:continue
  b=t.get_window_extent(f.canvas.get_renderer());assert b.x0>=0 and b.y0>=0 and b.x1<=f.bbox.x1 and b.y1<=f.bbox.y1,(t.get_text(),b)
 for ext in ['png','pdf']:f.savefig(o/f'Supplementary_Figure_S{n}_readable.{ext}',dpi=300,facecolor='white')
 for name,d in data.items():d.to_csv(o/f'plotted_{name}.tsv',sep='\t',index=False)
 (o/'typography_and_provenance.json').write_text(json.dumps({'size_inches':list(f.get_size_inches()),'minimum_font_pt':8,'axes_heading_pt':9,'panel_letter_pt':12,'sources':sources,'data_changed':False,'texts':[{'text':t.get_text(),'font_pt':t.get_fontsize()} for t in texts]},indent=2))
 plt.close(f)
# S2: same original two panels, time ranges, volume limits, means/SEM and colors.
g=read(5,'Time course');tests=read(5,'Growth comparisons');f,axs=plt.subplots(1,2,figsize=(6.5,3.6));f.subplots_adjust(left=.11,right=.98,bottom=.25,top=.79,wspace=.42)
for a,study,label,letter,ymax in zip(axs,['early1','early2'],['5 million cells without Matrigel','5 million cells with Matrigel'],['A','B'],[220,2100]):
 style(a);d=g[(g.study==study)&(g.inoculum_million==5)]
 for clone,col,l in [('WT20','#7093a4','WT'),('Mut61','#ce6546','Mut')]:
  x=d[d.clone==clone].sort_values('day');a.plot(x.day,x['mean'],color=col,marker='o',markersize=3,lw=1.4,label=l);a.fill_between(x.day,x['mean']-x['sem'],x['mean']+x['sem'],color=col,alpha=.15,lw=0)
 a.set_ylim(0,ymax);a.set_xlabel('Days after implantation');a.set_ylabel('Tumor volume (mm³)')
 if study=='early1':a.set_xlim(16,36);a.set_xticks([17,21,24,28,31,35])
 else:a.set_xlim(6,59);a.set_xticks([8,15,22,29,36,43,50,57])
 a.set_title(label,pad=22,fontsize=9)
 row=tests[(tests.study==study)&(tests.inoculum_million==5)].iloc[0];a.text(.02,1.025,f'n = {int(row.n_wt)} per group; Holm-adjusted P = {row.holm_p:.3f}',transform=a.transAxes,fontsize=8)
 p=a.get_position();f.text(p.x0-.07,.94,letter,fontsize=12,weight='bold')
f.legend(*axs[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.53,.02),ncol=2,frameon=False,handlelength=2.5)
save(f,2,{'growth':g[g.inoculum_million==5],'tests':tests[tests.inoculum_million==5]})
# S3: concentration response and low-dose time course.
rna=read(6,'Knockdown summary');ctg=read(7,'Time course');eff=rna[rna.condition=='PIK3CA DsiRNA'].sort_values('concentration_nM');low=ctg[ctg.assay=='DsiRNA 0.03 nM'];f,axs=plt.subplots(1,2,figsize=(6.5,3.3));f.subplots_adjust(left=.12,right=.98,bottom=.22,top=.88,wspace=.44)
a=axs[0];style(a);a.bar([0,1],eff.reduction_vs_control_pct,color=['#9ab0ba','#2f8f83'],width=.58);a.set_xticks([0,1],[f'{v:g} nM' for v in eff.concentration_nM]);a.set_ylim(0,80);a.set_ylabel('PIK3CA mRNA reduction (%)')
for i,y in enumerate(eff.reduction_vs_control_pct):a.text(i,y+2.5,f'{y:.0f}%',ha='center',fontsize=8)
a=axs[1];style(a)
for cond,label,col in [('Treatment','PIK3CA DsiRNA','#2f8f83'),('Control','Control DsiRNA','#6f7f89')]:
 x=low[low.condition==cond].sort_values('day');a.errorbar(x.day,x['mean'],yerr=x['sem'],color=col,marker='o',markersize=3,lw=1.4,capsize=2,label=label)
a.set_title('DsiRNA, 0.03 nM',fontsize=9);a.set_xticks(sorted(low.day.unique()));a.set_xlabel('Day');a.set_ylabel('D0-normalized CTG [fold]');a.legend(loc='upper left',frameon=False,fontsize=8)
for a,l in zip(axs,['A','B']):p=a.get_position();f.text(p.x0-.075,.94,l,fontsize=12,weight='bold')
save(f,3,{'rna':eff,'ctg':low})
print(O)
