from pathlib import Path
import os,json,types,textwrap
R=Path(__file__).resolve().parents[1];O=R/'results/figure5';O.mkdir(parents=True,exist_ok=True)
os.environ['MPLCONFIGDIR']=str(R/'results/.mplconfig');os.environ['MPLBACKEND']='Agg'
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.lines import Line2D
import pandas as pd
import fig5_style as old
import fig5_animals as animal
from animal_style import style
import fig5_workflow as flow
old.PAPER_BG=flow.PAPER_BG='white';old.GRID='#e2e2e2';style();plt.rcParams.update({'font.size':8,'axes.labelsize':9,'axes.titlesize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white'})
# Draw original vector workflow directly, retaining original cards/icons.
original_card=flow.add_small_card
# Add larger lettering with sufficient space under icons.
def card(*args,**kw):
 before=len(args[0].texts)
 if kw.get('icon')=='pill_blue.rendered.png':kw['icon_zoom']*=.45
 original_card(*args,**kw);t=args[0].texts[-1]
 if kw.get('icon'):
  x,y,w,h=args[1:5];t.set_y(y+h*(.35 if kw.get('icon')=='pill_blue.rendered.png' else .29))
flow.add_small_card=card
W,H=6.5,10.5;fig=plt.figure(figsize=(W,H),facecolor='white')
def ax(x,y,w,h):return fig.add_axes([x/W,y/H,w/W,h/H])
def text(x,y,s,**kw):return fig.text(x/W,y/H,s,**kw)
a=ax(.36,7.72,6.0,2.70);a.set(xlim=(0,1),ylim=(0,1));a.axis('off');flow.draw_workflow(a)
for t in a.texts:
 t.set_fontsize(9 if t.get_fontweight()=='bold' else 8)
 if t.get_text().startswith('Non-targeting'):t.set_text('Non-targeting control\nvs PIK3CA DsiRNA')
 # Keep every treatment name and readout while wrapping narrow cards.
 if t.get_text()=='WT and Mut\nxenografts':t.set_text('WT / Mut\nxenografts')
# Raise method icons away from the three-line treatment labels.
for artist in a.artists:
 x,y=artist.xy
 if .699<x<.825:artist.xy=(x,y+.025);artist.xybox=artist.xy
text(.65,10.43,'A',fontsize=12,weight='bold',va='top')
colors=['#2f8f83','#8a7148','#746781'];labels=['mRNA knockdown','In-vitro drug inhibition','In-vivo drug inhibition']
for bottom,top,i in [(5.78,7.35,0),(3.95,5.65,1),(.06,3.80,2)]:
 text(.15,(bottom+top)/2,labels[i],rotation=90,ha='center',va='center',fontsize=9,weight='bold',color=colors[i]);fig.add_artist(Line2D([.34/W,.34/W],[bottom/H,top/H],transform=fig.transFigure,color=colors[i],lw=2*72/25.4))
b=ax(1.05,6.18,2.15,.95);c=ax(4.1,6.18,2.15,.95);d=ax(1.05,4.48,2.15,.95);e=ax(4.1,4.48,2.15,.95)
old.panel_letter=lambda *args:None
src=R/'data/figures/fig5'
reps=pd.DataFrame()
rna=pd.read_csv(src/'plotted_rna.tsv',sep='\t').to_dict('records')
kd=pd.read_csv(src/'plotted_knockdown_ctg.tsv',sep='\t').to_dict('records')
old.plot_knockdown_rna(b,reps,rna);old.plot_knockdown_ctg(c,kd);c.set_title('DsiRNA, 10 nM',fontsize=9)
normalized=src
alp=pd.read_csv(normalized/'plotted_alpelisib.tsv',sep='\t');cop=pd.read_csv(normalized/'plotted_copanlisib.tsv',sep='\t')
old.plot_drug_ctg(d,alp.to_dict('records'),'Alpelisib, 5 µM','D',21);old.plot_drug_ctg(e,cop.to_dict('records'),'Copanlisib, 1 µM','E',13.8)
b.set_ylabel('Relative PIK3CA\nmRNA')
for aa in [c,d,e]:aa.set_ylabel('D0-normalized\nCTG [fold]')
for aa in [b,c,d,e]:aa.tick_params(labelsize=8)
b.set_xticklabels(['Control\nDsiRNA','$\\it{PIK3CA}$\nDsiRNA']);c.legend(frameon=False,fontsize=8,loc='upper left',handlelength=1.3,labelspacing=.15,borderpad=.1)
for aa,l in [(b,'B'),(c,'C'),(d,'D'),(e,'E')]:
 pos=aa.get_position();fig.text(pos.x0-.075,pos.y1+.018,l,fontsize=12,weight='bold');aa.title.set_fontsize(9);aa.xaxis.label.set_fontsize(9);aa.yaxis.label.set_fontsize(9)
 for line in aa.lines:
  if line.get_marker() in ['o','s']:line.set_markersize(3.2)
handles=[Line2D([0],[0],color=col,ls=ls,lw=1.4,label=l) for col,ls,l in [(old.WT_COLOR,'-','WT'),(old.WT_COLOR,'--','WT + inhibitor'),(old.MUT_COLOR,'-','Mut'),(old.MUT_COLOR,'--','Mut + inhibitor')]]
fig.legend(handles=handles,loc='center',bbox_to_anchor=(.56,4.03/H),ncol=4,frameon=False,fontsize=8,handlelength=2.4,columnspacing=.9)
rows=[r for r in pd.read_csv(src/'plotted_in_vivo.tsv',sep='\t').to_dict('records') if r['study'].startswith('efficacy_') and r['phase']=='efficacy'];effects=[r for r in pd.read_csv(src/'plotted_effects.tsv',sep='\t').to_dict('records') if r['analysis_role']=='primary'];design=pd.read_csv(src/'plotted_design.tsv',sep='\t').to_dict('records')
for letter,drug,g,y in [('F','Alpelisib',3,2.48),('G','Copanlisib',5,.5)]:
 for x,clone in [(1.05,'WT20'),(4.1,'Mut61')]:
  aa=ax(x,y,2.15,.9);animal.draw(aa,clone,g,rows,effects,design);aa.set_title('WT' if clone=='WT20' else 'Mut',fontsize=9,color=animal.COLORS[clone],pad=21);aa.tick_params(labelsize=8)
  for t in aa.texts:
   if t.get_text().startswith('Grouped'):t.set_text(t.get_text().replace(' days after inoculation',' days after inoculation'));t.set_fontsize(8)
 dose=next(animal.n(r,'dose_mg_kg') for r in effects if int(r['group'])==g)
 text(.65,y+1.30,letter,fontsize=12,weight='bold');text(3.7,y+1.30,f'{drug}, {dose:g} mg/kg',ha='center',fontsize=9,weight='bold')
 fig.legend(handles=animal.legend_handles(),loc='center',bbox_to_anchor=(.56,(y+1.13)/H),ncol=2,frameon=False,handlelength=3.5,fontsize=8)
for t in fig.findobj(Text):
 if t.get_text() and t.get_fontsize()<8:t.set_fontsize(8)
__import__('gene_labels').italicize_genes(fig);fig.canvas.draw();texts=[t for t in fig.findobj(Text) if t.get_visible() and t.get_text()];assert min(t.get_fontsize() for t in texts)>=8
for ext in ['png','pdf']:fig.savefig(O/f'Figure5_readable.{ext}',dpi=300,facecolor='white')
(O/'text_audit.json').write_text(json.dumps([{'text':t.get_text(),'font_pt':t.get_fontsize()} for t in texts],indent=2))
for name,records in [('rna',rna),('knockdown_ctg',kd),('in_vivo',rows),('effects',effects),('design',design)]:pd.DataFrame(records).to_csv(O/f'plotted_{name}.tsv',sep='\t',index=False)
alp.to_csv(O/'plotted_alpelisib.tsv',sep='\t',index=False);cop.to_csv(O/'plotted_copanlisib.tsv',sep='\t',index=False)
(O/'provenance.json').write_text(json.dumps({'size_inches':[W,H],'minimum_font_pt':8,'data_changed':False,'drug_ctg_source':str(normalized),'note':'Final manuscript layout; preserve the stated physical dimensions.'},indent=2));print(O)
