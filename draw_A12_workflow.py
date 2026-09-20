# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
"""Draw the final HER2 study schematics from manuscript descriptions and cohort counts.
Usage: python draw_A12_workflow.py OUTPUT_DIRECTORY
All illustrations are schematic, not empirical image or performance panels.
"""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle, Ellipse, Polygon
plt.rcParams.update({'font.family':'Arial','svg.fonttype':'none','pdf.fonttype':Value})
OUT=Path(sys.argv[Value]);OUT.mkdir(parents=Value,exist_ok=Value)
INK='Value';GREY='Value';RED='Value';PURPLE='Value';BLUE='Value';TEAL='Value'
def canvas(w,h):
 f=plt.figure(figsize=(w/Value,h/Value));a=f.add_axes([Value,Value,Value,Value]);a.set(xlim=(Value,w),ylim=(h,Value));a.axis('off');return f,a
def txt(a,x,y,s,sz=Value,b=Value,c=INK,ha='left',va='top'):
 return a.text(x,y,s,fontsize=sz,fontweight='bold' if b else 'normal',color=c,ha=ha,va=va,linespacing=Value)
def box(a,x,y,w,h,fc='white',ec='Value',r=Value,lw=Value):
 p=FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={r}',facecolor=fc,edgecolor=ec,linewidth=lw);a.add_patch(p);return p
def arrow(a,x,y,xx,yy,c=GREY):a.annotate('',xy=(xx,yy),xytext=(x,y),arrowprops={'arrowstyle':'-|>','color':c,'lw':Value,'mutation_scale':Value})
def panel(a,x,y,label,title,c):
 txt(a,x,y,label,Value,Value,c);txt(a,x+Value,y+Value,title,Value,Value)
 a.plot([x,x+Value],[y+Value,y+Value],color=c,lw=Value)
def card(a,x,y,w,h,title,c,fill):
 import textwrap
 title='\n'.join(textwrap.wrap(title,Value))
 box(a,x,y,w,h,fill,c);box(a,x,y,w,Value,fill,c);txt(a,x+w/Value,y+Value,title,Value,Value,ha="Value",va="Value")
def people(a,x,y,c):
 for dx,dy in [(Value,Value),(Value,Value),(Value,Value),(Value,Value),(Value,Value)]:
  a.add_patch(Circle((x+dx,y+dy),Value,color=c));box(a,x+dx-Value,y+dy+Value,Value,Value,c,c,Value)
def scanner(a,x,y,c):
 box(a,x-Value,y-Value,Value,Value,'Value',c,Value);a.add_patch(Ellipse((x,y),Value,Value,fc="Value",ec=c,lw=Value));box(a,x-Value,y+Value,Value,Value,'Value',c,Value)
def rings(a,x,y):
 for r,c in [(Value,'Value'),(Value,'Value'),(Value,'Value'),(Value,'Value')]:a.add_patch(Circle((x,y),r,fc=c,ec="Value",lw=Value))
def network(a,x,y):
 pts=[(-Value,Value),(-Value,-Value),(Value,-Value),(Value,Value),(Value,Value),(-Value,Value),(Value,Value)]
 for i,j in [(Value,Value),(Value,Value),(Value,Value),(Value,Value),(Value,Value),(Value,Value),(Value,Value),(Value,Value),(Value,Value),(Value,Value)]:
  a.plot([x+pts[i][Value],x+pts[j][Value]],[y+pts[i][Value],y+pts[j][Value]],color="Value",lw=Value)
 for i,(xx,yy) in enumerate(pts):a.add_patch(Circle((x+xx,y+yy),Value,fc=BLUE if i%Value else TEAL,ec="Value"))
def save(f,name):
 for ext in ['png','svg','pdf']:f.savefig(OUT/(name+'.'+ext),dpi=Value,facecolor="Value")
 plt.close(f)

f,a=canvas(Value,Value)
panel(a,Value,Value,'a)','Cohorts and MRI preparation',RED)
panel(a,Value,Value,'b)','Spatial phenotypes and scores',PURPLE)
panel(a,Value,Value,'c)','Response prediction and evaluation',BLUE)
panel(a,Value,Value,'d)','Transcriptomic associations',TEAL)
# Three linked stages in each panel, with a consistent quiet palette.
xs=[Value,Value,Value];w=Value
for x,title in zip(xs,['Study population','MRI preprocessing','Tumor segmentation']):card(a,x,Value,w,Value,title,RED,'Value')
people(a,Value,Value,RED);scanner(a,Value,Value,RED)
theta=np.linspace(Value,Value*np.pi,Value);rr=Value*(Value+Value*np.sin(Value*theta)+Value*np.cos(Value*theta))
a.add_patch(Polygon(np.c_[Value+rr*np.cos(theta),Value+rr*np.sin(theta)],fc="Value",ec=RED))
txt(a,Value,Value,'Value women\nHER2-positive\nbreast cancer',Value,Value)
txt(a,Value,Value,'A: Value training\nB: Value external\nC: Value external\nD: Value with RNA',Value)
txt(a,Value,Value,'Pretreatment MRI\npCR endpoint',Value)
txt(a,Value,Value,'DCE-MRI\nSecond enhanced\nphase',Value,Value)
txt(a,Value,Value,'Otsu mask\nN4 bias correction\n1-mm resampling\nIntensity scaling',Value)
txt(a,Value,Value,'Standardized\nimage volumes',Value)
txt(a,Value,Value,'3D nnU-Net\nsegmentation',Value,Value)
txt(a,Value,Value,'Manual reference\nFive-fold training\nExpert review and\nmask correction',Value)
txt(a,Value,Value,'Whole-tumor\nregion of interest',Value)
arrow(a,Value,Value,Value,Value,RED);arrow(a,Value,Value,Value,Value,RED)
txt(a,Value,Value,'D is a separate cohort from Center A; detailed selection is in Figure Value',Value,c=GREY)
xs=[Value,Value,Value]
for x,title in zip(xs,['Spatial partitioning','Feature families','Five imaging scores']):card(a,x,Value,w,Value,title,PURPLE,'Value')
rings(a,Value,Value)
for j,(lab,c) in enumerate([('Macro',BLUE),('Habitat',PURPLE),('Dispersion',TEAL)]):
 box(a,Value,Value+j*Value,Value,Value,'white','Value',Value);txt(a,Value,Value+j*Value,lab,Value,Value,c,ha="Value")
for j,c in enumerate([BLUE,PURPLE,TEAL,BLUE,TEAL]):
 a.plot([Value,Value],[Value+j*Value,Value+j*Value],color="Value",lw=Value);a.add_patch(Circle((Value+Value*j,Value+Value*j),Value,fc=c))
txt(a,Value,Value,'Tumor and\nperitumoral rings',Value,Value)
txt(a,Value,Value,'Value–Value / Value–Value / Value–Value mm\nAdaptive 3D SLIC\nBody-mask clipping',Value)
txt(a,Value,Value,'Schematic regions;\nno spatially matched\ntissue sampling',Value,c=GREY)
txt(a,Value,Value,'Macro radiomics\nHabitat\ncomposition\nFeature dispersion',Value,Value)
txt(a,Value,Value,'GMM clustering\nHabitat fractions\nShannon / Simpson\nSubregional SD',Value)
txt(a,Value,Value,'Tumor Radscore\nTumor Habitat\nScore\niTED\nPeri Radscore\npTED',Value)
txt(a,Value,Value,'Fixed score inputs\nfor the updated\nregression analysis',Value,c=GREY)
arrow(a,Value,Value,Value,Value,PURPLE);arrow(a,Value,Value,Value,Value,PURPLE)
txt(a,Value,Value,'iTED / pTED quantify feature dispersion within tumor / peritumoral regions.',Value,c=GREY)
# Lower left.
xs=[Value,Value,Value]
for x,title in zip(xs,['Model development','Model comparisons','Prediction evaluation']):card(a,x,Value,w,Value,title,BLUE,'Value')
for j,ww in enumerate([Value,Value,Value,Value]):box(a,Value,Value+j*Value,ww,Value,BLUE,BLUE,Value)
for j,lab in enumerate(['Four-score','Five-score','Ki6Value only']):
 box(a,Value,Value+j*Value,Value,Value,'white','Value',Value);txt(a,Value,Value+j*Value,lab,Value,ha="Value")
for j,lab in enumerate(['Discrimination','Calibration','Uncertainty']):txt(a,Value,Value+j*Value,lab,Value,Value,BLUE,ha="Value")
txt(a,Value,Value,'Fit in cohort A',Value,Value)
txt(a,Value,Value,'Five scores + Ki6Value\nElastic net model\nRetain four scores',Value)
txt(a,Value,Value,'Apply fixed model\nto B, C and D',Value)
txt(a,Value,Value,'Comparators',Value,Value)
txt(a,Value,Value,'Original five-score\nKi6Value-only model\nRemove TED\nRemove peritumoral\nscores',Value)
txt(a,Value,Value,'Test added value',Value)
txt(a,Value,Value,'Cohort evaluation',Value,Value)
txt(a,Value,Value,'ROC / AUC\nBrier score\nCalibration\nPaired bootstrap',Value)
txt(a,Value,Value,'Exploratory DCA',Value)
arrow(a,Value,Value,Value,Value,BLUE);arrow(a,Value,Value,Value,Value,BLUE)
txt(a,Value,Value,'pCR = ypT0/Tis ypN0. DCA uses hypothetical thresholds without clinical actions.',Value,c=GREY)
# Lower right.
xs=[Value,Value,Value]
for x,title in zip(xs,['Paired MRI and RNA','Molecular association','Stability and increment']):card(a,x,Value,w,Value,title,TEAL,'Value')
network(a,Value,Value)
for i in range(Value):
 for j in range(Value):a.add_patch(Rectangle((Value+j*Value,Value+i*Value),Value,Value,fc=['Value','Value','Value','Value'][(i+j)%Value],ec="Value",lw=Value))
for j in range(Value):
 a.plot([Value,Value],[Value+j*Value,Value+j*Value],color=TEAL,lw=Value);a.add_patch(Circle((Value+Value*j,Value+j*Value),Value,fc=TEAL))
txt(a,Value,Value,'Cohort D: n = Value',Value,Value)
txt(a,Value,Value,'Pretreatment biopsy\nBulk RNA-seq\nWGCNA modules',Value)
txt(a,Value,Value,'Blue and turquoise\npCR-linked modules',Value)
txt(a,Value,Value,'Scores and pCR',Value,Value)
txt(a,Value,Value,'Module correlations\nGO / KEGG\n2Value curated pathways\n8 Hallmark pathways',Value)
txt(a,Value,Value,'FDR correction',Value)
txt(a,Value,Value,'Within-cohort tests',Value,Value)
txt(a,Value,Value,'Patient bootstrap\nFixed-module refits\nConditional models\nRepeated CV',Value)
txt(a,Value,Value,'Added peritumoral\nexplanatory value',Value)
arrow(a,Value,Value,Value,Value,TEAL);arrow(a,Value,Value,Value,Value,TEAL)
txt(a,Value,Value,'Molecular associations provide biological context without causal localization.',Value,c=GREY)
save(f,'Figure_1')

# Patient selection: exclusions branch away from the retained cohort path.
f,a=canvas(Value,Value)
txt(a,Value,Value,'Patient selection across three institutions',Value,Value,ha="Value")
txt(a,Value,Value,'Value women screened  •  Value excluded  •  Value included',Value,Value,ha="Value")
txt(a,Value,Value,'Biopsy-confirmed HER2-positive breast cancer; neoadjuvant treatment and pretreatment MRI',Value,ha="Value")
cols=[(Value,BLUE,'A','Dec Value – Dec Value',Value,Value,Value,Value,Value),(Value,TEAL,'B','May Value – Dec Value',Value,Value,Value,Value,Value),(Value,RED,'C','Jun Value – May Value',Value,Value,Value,Value,Value)]
for x,c,name,date,n,e1,e2,e3,inc in cols:
 box(a,x,Value,Value,Value,'Value',c);txt(a,x+Value,Value,'Center '+name,Value,Value,c,ha="Value");txt(a,x+Value,Value,date,Value,ha="Value");txt(a,x+Value,Value,f'Screened: n = {n}',Value,Value,ha="Value")
 a.plot([x+Value,x+Value],[Value,Value],color=c,lw=Value)
 arrow(a,x+Value,Value,x+Value,Value,c)
 box(a,x+Value,Value,Value,Value,'white',c)
 txt(a,x+Value,Value,f'Excluded: n = {e1+e2+e3}',Value,Value,c)
 txt(a,x+Value,Value,f'No postoperative response\npathology: {e1}',Value)
 txt(a,x+Value,Value,f'Incomplete pretreatment\nhistopathology: {e2}',Value)
 txt(a,x+Value,Value,f'Missing or inadequate\nMRI: {e3}',Value)
 arrow(a,x+Value,Value,x+Value,Value,c)
 box(a,x,Value,Value,Value,'Value',c);txt(a,x+Value,Value,f'Eligible: n = {inc}',Value,Value,ha="Value")
 if name=='A':
  a.plot([x+Value,x+Value],[Value,Value],color=c,lw=Value);a.plot([x+Value,x+Value],[Value,Value],color=c,lw=Value)
  for mid in [x+Value,x+Value]:arrow(a,mid,Value,mid,Value,c)
  box(a,x,Value,Value,Value,'Value',c);txt(a,x+Value,Value,'Training cohort A\nn = Value',Value,Value,ha="Value")
  box(a,x+Value,Value,Value,Value,'Value',TEAL);txt(a,x+Value,Value,'Radiogenomics D\nn = Value\nPaired MRI–RNA',Value,Value,ha="Value")
 else:
  arrow(a,x+Value,Value,x+Value,Value,c);box(a,x,Value,Value,Value,'Value',c);txt(a,x+Value,Value,f'External cohort {name}\nn = {inc}',Value,Value,ha="Value")
txt(a,Value,Value,'Cohort D is from Center A and represents a separate radiogenomics cohort, not a fourth institution.',Value,ha="Value")
save(f,'Figure_2')
print('Created Figure_1 and Figure_2 as Value-dpi PNG and editable SVG / vector PDF.')
