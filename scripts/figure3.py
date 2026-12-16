"""Preserve current Figure3 panel content; improve final-size typography."""
from pathlib import Path
import os,json,hashlib
R=Path(__file__).resolve().parents[1];O=R/'results/figure3';O.mkdir(parents=True,exist_ok=True)
os.environ['MPLCONFIGDIR']=str(R/'results/.mplconfig')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import pandas as pd
import fig3_maps as p
import fig3_loops as orig
p.PAPER_BG=orig.PAPER_BG='white';p.GRID=orig.GRID='#e2e2e2'
p.set_style();plt.rcParams.update({'font.size':8,'axes.labelsize':9,'axes.titlesize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white'})
matrices,contexts,hic,loops,context_loops=[pd.read_csv(R/'data/figures/fig3'/f'plotted_{n}.tsv',sep='\t') for n in ['heatmap','biosamples','hic_summary','loops','context_loops']]
assert loops.label.str.contains(r'\bCTCF\b').all() and context_loops.label.str.contains(r'\bCTCF\b').all()
fig=plt.figure(figsize=(6.5,8.5),facecolor='white')
a=fig.add_axes([.07,.765,.43,.195]);cc=fig.add_axes([.13,.425,.35,.16]);d=fig.add_axes([.29,.055,.60,.27])
orig.draw_chiapet(a,loops,context_loops)
# Enlarge glyph heights only, keeping genomic interval endpoints unchanged.
for patch in a.patches:
 if isinstance(patch,Rectangle):
  mid=patch.get_y()+patch.get_height()/2
  patch.set_height(patch.get_height()*1.55);patch.set_y(mid-patch.get_height()/2)
for coll in a.collections:coll.set_sizes([10])

# Move dataset labels inside the left panel instead of outside the page.
for t in a.texts:
 t.set_x(-2);t.set_ha('left');t.set_y(t.get_position()[1]+.32);t.set_fontsize(9)
a.set_xlabel('Position relative to\nPIK3CA TSS [kb]')
leg=a.get_legend();handles=leg.legend_handles;labels=[t.get_text() for t in leg.get_texts()]
labels=[s.replace(' contact anchor',' anchor') for s in labels]
a.legend(handles,labels,loc='upper center',bbox_to_anchor=(.5,-.36),ncol=2,fontsize=8,frameon=False,handlelength=1.0,handletextpad=.4,columnspacing=.7,labelspacing=.4)
orig.draw_hic(cc,hic);cc.set_ylabel('Promoter to mutation\ncontact enrichment');cc.set_ylim(0,6.7)
# Preserve values; spell the percentile annotation without an incorrect ordinal suffix.
for t in cc.texts:
 lines=t.get_text().split('\n');t.set_text(lines[0].replace('x','×')+'\nPercentile: '+lines[1].replace('th pct.',''))
axes=[]
for y,dataset in [(.74,'A549'),(.455,'MCF-7')]:
 ax=fig.add_axes([.635,y,.275,.21]);axes.append(ax)
 im=p.draw_local_map(ax,matrices.loc[matrices.dataset.eq(dataset)],dataset)
 ax.set_xlabel('');ax.set_ylabel('');ax.set_title(ax.get_title(),fontsize=9,pad=4)
 cb=fig.colorbar(im,cax=fig.add_axes([.923,y+.025,.014,.16]));cb.set_label('Contact enrichment',fontsize=9,labelpad=4);cb.ax.tick_params(labelsize=8,length=2,pad=2)
axes[1].set_xlabel('Position relative to\nPIK3CA TSS [kb]',fontsize=9)
fig.text(.557,.705,'Position relative to PIK3CA TSS [kb]',rotation=90,ha='center',va='center',fontsize=9)
h=[Line2D([0],[0],color=p.PROMOTER_COLOR,lw=1,label='Promoter bin'),Line2D([0],[0],color=p.MUTATION_COLOR,ls=(0,(3,2)),lw=1,label='Mutation bin'),Rectangle((0,0),1,1,fill=False,ec=p.MUTATION_COLOR,label='Focal contact')]
axes[0].legend(handles=h,loc='upper right',fontsize=8,frameon=True,facecolor='white',edgecolor='#e2e2e2',framealpha=.92,handlelength=1.2,labelspacing=.2,borderpad=.25)
p.draw_contexts(d,contexts)
for t in d.texts:
 t.set_transform(d.get_yaxis_transform());t.set_x(1.14)
d.set_xlabel('Promoter to mutation contact enrichment',fontsize=9)
for x,y,t in [(.02,.98,'A'),(.54,.98,'B'),(.02,.615,'C'),(.02,.365,'D')]:fig.text(x,y,t,fontsize=12,weight='bold',va='top')
for t in fig.findobj(Text):
 if t.get_text() and t.get_fontsize()<8:t.set_fontsize(8)
__import__('gene_labels').italicize_genes(fig);fig.canvas.draw()
texts=[t for t in fig.findobj(Text) if t.get_visible() and t.get_text()]
assert min(t.get_fontsize() for t in texts)>=8
for ext in ['png','pdf']:fig.savefig(O/f'Figure3_CTCF_only.{ext}',dpi=300,facecolor='white')
(O/'text_audit.json').write_text(json.dumps([{'text':t.get_text(),'font_pt':t.get_fontsize()} for t in texts],indent=2))
for name,df in [('heatmap',matrices),('biosamples',contexts),('hic_summary',hic),('loops',loops),('context_loops',context_loops)]:df.to_csv(O/f'plotted_{name}.tsv',sep='\t',index=False)
(O/'provenance.json').write_text(json.dumps({'size_inches':[6.5,8.5],'source_script':'scripts/figure3.py','data_changed':False,'biosample_rows':len(contexts),'minimum_font_pt':8,'headings_axis_labels_pt':9,'panel_letters_pt':12,'background':'white'},indent=2))
print(O)
