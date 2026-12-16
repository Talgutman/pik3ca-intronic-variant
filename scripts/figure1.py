"""Stack original Figure1 designs; preserve raster pathway, rebuild original A/C."""
from pathlib import Path
import os,json,csv
R=Path(__file__).resolve().parents[1];O=R/'results/figure1';O.mkdir(parents=True,exist_ok=True)
os.environ['MPLCONFIGDIR']=str(R/'results/.mplconfig')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.text import Text
import fig1_style as old
from locus import EXONS,TSS,MUTATION
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42})
fig=plt.figure(figsize=(6.5,8.2),facecolor='white')
a=fig.add_axes([.075,.851,.88,.14]);b=fig.add_axes([.08,.493,.84,.351]);c=fig.add_axes([.025,.012,.96,.472])
for ax in (a,b,c):ax.axis('off')
for y,l in [(.995,'A'),(.847,'B'),(.485,'C')]:fig.text(.025,y,l,fontsize=12,weight='bold',va='top')
# A: original scaled exon/intron design, TSS, distance, coordinate and scale annotations.
a.set(xlim=(-4,98),ylim=(-1.05,1.25))
a.text(0,1.1,'PIK3CA locus',fontsize=10,weight='bold')
a.text(0,.75,'PIK3CA-201 / ENST00000263967',fontsize=8,color=old.MUTED)
for (_,end),(start,_) in zip(EXONS[:-1],EXONS[1:]):a.add_patch(Rectangle(((end-TSS)/1000,-.04),(start-end)/1000,.1,fc='#d8c7a1',lw=0))
for start,end in EXONS:a.add_patch(Rectangle(((start-TSS)/1000,-.04),(end-start)/1000,.1,fc='#5c7f86',lw=0))
m=(MUTATION-TSS)/1000
mon=old.MUT
a.plot([m,m],[-.2,.35],color=mon,lw=.8,ls='--');a.text(m,.43,'G>C mutation\nchr3:179,203,524',ha='center',fontsize=8,color=mon,weight='bold')
a.scatter([0],[.01],s=20,color=old.COMP,zorder=4)
a.text(0,-.3,'TSS\nchr3:179,148,357',ha='left',va='top',fontsize=8,color=old.COMP)
a.text(-1,.16,'5′',fontsize=8);a.text(92,.16,'3′',fontsize=8)
a.annotate('',xy=(m,-.80),xytext=(0,-.80),arrowprops=dict(arrowstyle='<->',lw=.8,color=old.MUTED));a.text(m/2,-1.01,f'{m:.1f} kb',ha='center',fontsize=9)
a.plot([80,90],[.86,.86],color=old.MUTED,lw=.8);a.text(85,1.0,'10 kb',ha='center',fontsize=8)
for x,txt,col in [(73,'exon','#5c7f86'),(73,'intron','#d8c7a1')]:
 y=-.48 if txt=='exon' else -.83
 a.add_patch(Rectangle((x,y),3,.11,fc=col,lw=0));a.text(x+4,y+.02,txt,fontsize=8,va='center')
# Original illustrated pathway with vector labels at final print sizes.
b.imshow(plt.imread(R/'assets/pathway_no_labels.png'),extent=(0,1554,1012,0));b.set_aspect('equal')
labels=[(132,80,'RTK',9,'black'),(570,129,'PIP₂',9,'#005b59'),(982,129,'PIP₃',9,'#0a5010'),(780,145,'PI3K',9,'black'),(780,280,'PTEN',9,'black'),(797,417,'PDK1',9,'black'),(1185,417,'mTORC2',8,'black'),(984,533,'AKT',9,'white'),(982,700,'mTORC1',8,'white'),(808,872,'S6K',9,'black'),(1129,872,'4EBP1',9,'black')]
for x,y,label,size,color in labels:b.text(x,y,label,fontsize=size,fontfamily='DejaVu Sans' if label.startswith('PIP') else 'Arial',weight='bold',color=color,ha='center',va='center')
# Larger phosphate symbols; constant marker size is in print points.
for x in [202,305]:
 for y in [315,374,433]:
  b.plot(x,y,marker='o',ms=10.5,mfc='#d7c4eb',mec='#171139',mew=.7,linestyle='None')
  b.text(x,y,'P',fontsize=8,color='#171139',ha='center',va='center')

# C: same nested-card structure, with shorter connectors and tighter spacing.
c.set(xlim=(0,6.24), ylim=(0,3.87))
def box(x,y,w,h,fc,ec,dash=False):
 return old.c_round_box(c,x,y,w,h,'',facecolor=fc,edgecolor=ec,radius=.06,lw=.9,linestyle=(0,(4,2)) if dash else '-')
def txt(x,y,t,size=8,bold=False,col=None):
 return c.text(x,y,t,fontsize=size,weight='bold' if bold else 'normal',va='center',color=col or old.INK,linespacing=1.0)
box(1.42,3.38,3.5,.43,old.SOFT_RED,old.MUT)
c.text(3.17,3.595,'Focal noncoding PIK3CA mutation\nG>C at chr3:179,203,524',ha='center',va='center',fontsize=9,weight='bold',color=old.INK)
box(.12,.06,2.07,3.08,old.SOFT_COMP,old.COMP,True)
box(2.33,.06,3.82,3.08,old.SOFT_EXP,old.EXP,True)
txt(.24,2.94,'Computational analyses',9,True)
txt(2.45,2.94,'Experimental analyses',9,True)
for end in [(1.155,3.14),(4.24,3.14)]:old.c_arrow(c,(3.17,3.38),end,lw=.8)
box(2.43,.14,1.88,2.55,old.SOFT_EXP,old.EXP)
box(4.43,.14,1.62,2.55,old.SOFT_EXP,old.EXP)
txt(2.54,2.49,'Cell-line model',9,True);txt(4.54,2.49,'Mouse model',9,True)
def card(x,y,w,h,title,detail,col,fill):
 box(x,y,w,h,fill,col)
 txt(x+.055,y+h-.105,title,9,True)
 txt(x+.055,y+(.16 if '\n' in detail else .12),detail,8,col=old.MUTED)
comp=[('TCGA expression data','22 cohorts;\ncarriers vs. non-carriers'),('Enformer predictions','WT vs. Mut sequences;\nother intronic G>C variants'),('Chromatin contacts','Hi-C: 194 cell/tissue groups;\nCTCF ChIA-PET: A549, MCF-7'),('Regulatory annotation','ENCODE regulatory elements')]
for i,(t,d) in enumerate(comp):card(.19,2.17-i*.66,1.93,.57,t,d,old.COMP,old.COMP_CARD)
cell=[('A549 clones','WT vs. Mut'),('PIK3CA mRNA','qPCR comparison'),('Cell growth','viability over time'),('PIK3CA knockdown','reduced PIK3CA; cell viability'),('PI3K inhibitors','alpelisib or copanlisib')]
for i,(t,d) in enumerate(cell):card(2.49,1.94-i*.43,1.76,.36,t,d,old.EXP,old.EXP_CARD)
card(4.49,1.94,1.5,.36,'Xenograft growth','Untreated WT vs. Mut',old.EXP,old.EXP_CARD)
card(4.49,1.40,1.5,.47,'PI3K inhibitors','TGI: alpelisib\nor copanlisib',old.EXP,old.EXP_CARD)
fig.canvas.draw()
texts=[t for t in fig.findobj(Text) if t.get_visible() and t.get_text()]
assert min(t.get_fontsize() for t in texts)>=8
for ext in ['png','pdf']:fig.savefig(O/f'Figure1_final.{ext}',dpi=300,facecolor='white')
(O/'design_notes.json').write_text(json.dumps(dict(size_inches=[6.5,8.2],vector_text_min_pt=8,headings_pt=9,panel_letters_pt=12,pathway='Illustrated background retained; all labels replaced by vector text at 8–9 pt; phosphate symbols enlarged',note='6.5 × 8.2 inches, 300 dpi; all lettering >=8 pt. No scaling below this size.'),indent=2))
(O/'text_audit.json').write_text(json.dumps([{'text':t.get_text(),'font_pt':t.get_fontsize()} for t in texts],indent=2))
print(O)
