from pathlib import Path
import os,json,types
R=Path(__file__).resolve().parents[1];O=R/'results/figure4';O.mkdir(parents=True,exist_ok=True)
os.environ['MPLCONFIGDIR']=str(R/'results/.mplconfig');os.environ['MPLBACKEND']='Agg'
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.lines import Line2D
import pandas as pd
import fig4_style as f4
import fig4_workflow as flow
f4.PAPER_BG=flow.PAPER_BG='white';f4.GRID='#e2e2e2';f4.set_style();plt.rcParams.update({'font.size':8,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white'})
direct,ctg,raw=[pd.read_csv(R/'data/figures/fig4'/f'plotted_{n}.tsv',sep='\t') for n in ['qpcr','ctg','xenograft_measurements']]
base=R/'data/figures/fig4'
growth=raw.groupby(['clone','day']).volume_mm3.agg(['count','mean','std','sem']).reset_index()
fig=plt.figure(figsize=(6.5,8.0),facecolor='white')
a=fig.add_axes([.025,.605,.95,.375]);b=fig.add_axes([.13,.345,.34,.20]);c=fig.add_axes([.62,.345,.34,.20]);d=fig.add_axes([.13,.10,.83,.16])
a.set(xlim=(0,1),ylim=(.12,.99));a.axis('off');flow.draw_bioicons_workflow(a)
# Keep native artwork, and give longer descriptions enough line spacing.
for t in a.texts:
 t.set_fontsize(9 if t.get_fontweight()=='bold' else 8)
 if t.get_text()=='lung\nadenocarcinoma\ncell line':t.set_y(.774)
 if t.get_text() in ['RT-qPCR','CellTiter-Glo','Cell inoculation','Xenografts']:t.set_y(.32)
 if t.get_position()[1]<.28:t.set_y(.245)
f4.plot_qpcr_panel(b,direct);f4.plot_ctg_panel(c,ctg);c.set_ylim(.75,26);c.get_legend().remove()
for clone,col in [('WT20',f4.WT_COLOR),('Mut61',f4.MUT_COLOR)]:
 s=growth[growth.clone==clone].sort_values('day');x=s.day.to_numpy();y=s['mean'].to_numpy();e=s['sem'].to_numpy()
 d.fill_between(x,y-e,y+e,color=col,alpha=.14,linewidth=0);d.plot(x,y,color=col,lw=1.6,marker='o',ms=3.2)
d.set(xlabel='Days after implantation',ylabel='Tumor volume (mm³)',ylim=(0,2100),xlim=(6,59),xticks=[8,15,22,29,36,43,50,57]);f4.clean_axis(d,grid_axis='y')
for ax in [b,c,d]:
 ax.set_title('');ax.xaxis.label.set_fontsize(9);ax.yaxis.label.set_fontsize(9);ax.tick_params(labelsize=8)
for x,y,label in [(.02,.99,'A'),(.025,.58,'B'),(.535,.58,'C'),(.025,.29,'D')]:fig.text(x,y,label,fontsize=12,weight='bold',va='top')
fig.legend(handles=[Line2D([0],[0],color=col,marker='o',lw=1.6,ms=4,label=label) for label,col in [('WT',f4.WT_COLOR),('Mut',f4.MUT_COLOR)]],loc='lower center',bbox_to_anchor=(.5,.015),ncol=2,frameon=False,fontsize=8)
for t in fig.findobj(Text):
 if t.get_text() and t.get_fontsize()<8:t.set_fontsize(8)
__import__('gene_labels').italicize_genes(fig);fig.canvas.draw();texts=[t for t in fig.findobj(Text) if t.get_visible() and t.get_text()];assert min(t.get_fontsize() for t in texts)>=8
for ext in ['png','pdf']:fig.savefig(O/f'Figure4_readable.{ext}',dpi=300,facecolor='white')
for name,df in [('qpcr',direct),('ctg',ctg),('xenograft_measurements',raw),('xenograft_summary',growth)]:df.to_csv(O/f'plotted_{name}.tsv',sep='\t',index=False)
(O/'text_audit.json').write_text(json.dumps([{'text':t.get_text(),'font_pt':t.get_fontsize()} for t in texts],indent=2))
(O/'provenance.json').write_text(json.dumps({'size_inches':[6.5,8.0],'min_font_pt':8,'axes_headings_pt':9,'data_changed':False,'ctg_ylim':[.75,26],'xenograft_source':str(base),'study':'early2','inoculum_million':10,'clones':['WT20','Mut61']},indent=2));print(O)
