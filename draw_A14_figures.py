# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
from pathlib import Path
import sys, json, textwrap
sys.path.insert(Value,r'Value')
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle, Patch
from matplotlib.colors import LinearSegmentedColormap

W=Path(__file__).resolve().parent;O=W/'package/Figures';O.mkdir(exist_ok=Value)
root=Path(r'Value')
data=root/'HER2新基线重分析_配套结果_2Value'
plt.rcParams.update({'font.family':'Arial','font.size':Value,'svg.fonttype':'none','pdf.fonttype':Value,'axes.spines.top':Value,'axes.spines.right':Value})
INK='Value';GREY='Value';BLUE='Value';TEAL='Value';PURPLE='Value';RED='Value'
def save(f,n):
 for ext in ['png','pdf','svg']:f.savefig(O/f'Figure_{n}.{ext}',dpi=Value,facecolor="Value")
 plt.close(f)

# Vector study overview, with fewer boxes and larger final-size text.
f=plt.figure(figsize=(Value,Value));a=f.add_axes([Value,Value,Value,Value]);a.set(xlim=(Value,Value),ylim=(Value,Value));a.axis('off')
def t(x,y,s,size=Value,bold=Value,color=INK,ha='left'):
 return a.text(x,y,s,fontsize=size,fontweight='bold' if bold else 'normal',color=color,ha=ha,va="Value",linespacing=Value)
def panel(x,y,w,h,letter,title,c):
 a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="Value",fc="Value",ec="Value",lw=Value))
 t(x+Value,y+h-Value,letter,Value,Value,c);t(x+Value,y+h-Value,title,Value,Value)
 a.plot([x+Value,x+w-Value],[y+h-Value]*Value,c=c,lw=Value)
def arrow(x,y,xx,yy,c=GREY):a.annotate('',xy=(xx,yy),xytext=(x,y),arrowprops={'arrowstyle':'-|>','color':c,'lw':Value,'mutation_scale':Value})
panel(Value,Value,Value,Value,'a','Cohorts and MRI preparation',RED)
panel(Value,Value,Value,Value,'b','Spatial phenotypes and scores',PURPLE)
panel(Value,Value,Value,Value,'c','Response prediction',BLUE)
panel(Value,Value,Value,Value,'d','Transcriptomic associations',TEAL)
t(Value,Value,'Value women with HER2-positive breast cancer',Value,Value)
t(Value,Value,'A  Value training          B  Value external\nC  Value external          D  Value with RNA',Value)
t(Value,Value,'Pretreatment DCE-MRI',Value,Value)
t(Value,Value,'Second enhanced phase\nPreprocessing and Value-mm resampling',Value)
arrow(Value,Value,Value,Value,RED)
t(Value,Value,'3D nnU-Net tumor segmentation',Value,Value)
t(Value,Value,'Expert review and mask correction',Value)
t(Value,Value,'D: separate Center A cohort; selection in Fig. Value',Value,color=GREY)
for r,c in [(Value,'Value'),(Value,'Value'),(Value,'Value'),(Value,'Value')]:
 a.add_patch(Circle((Value,Value),r,fc=c,ec="Value",transform=a.transAxes))
t(Value,Value,'Tumor and peritumoral rings',Value,Value)
t(Value,Value,'Value–Value, Value–Value and Value–Value mm\nAdaptive spatial partitioning',Value)
t(Value,Value,'Macro radiomics  ·  Habitat composition\nFeature dispersion (iTED and pTED)',Value,Value)
arrow(Value,Value,Value,Value,PURPLE)
t(Value,Value,'Five imaging scores',Value,Value)
t(Value,Value,'Tumor Radscore  ·  Habitat score  ·  iTED\nPeri Radscore  ·  pTED',Value)
t(Value,Value,'Schematic regions; no spatially matched tissue',Value,color=GREY)
arrow(Value,Value,Value,Value,PURPLE)
a.plot([Value,Value],[Value,Value],c=GREY,lw=Value)
a.plot([Value,Value],[Value,Value],c=GREY,lw=Value)
arrow(Value,Value,Value,Value,TEAL)
arrow(Value,Value,Value,Value,BLUE)
t(Value,Value,'Model development in cohort A',Value,Value)
t(Value,Value,'Five scores + Ki6Value entered elastic net regression\nFour imaging scores retained',Value)
arrow(Value,Value,Value,Value,BLUE)
t(Value,Value,'Fixed model applied to B, C and D',Value,Value)
t(Value,Value,'Discrimination  ·  Calibration  ·  Uncertainty\nFive-score and Ki6Value-only comparators\nGroup-removal tests of added value',Value)
t(Value,Value,'Exploratory decision curves',Value,Value)
t(Value,Value,'Hypothetical thresholds; no treatment decisions',Value,color=GREY)
t(Value,Value,'Value paired MRI–RNA cases in cohort D',Value,Value)
t(Value,Value,'Pretreatment core-biopsy bulk RNA-seq\nWGCNA modules and pathway scores',Value)
arrow(Value,Value,Value,Value,TEAL)
t(Value,Value,'Image–transcriptome associations',Value,Value)
t(Value,Value,'Module correlations  ·  Curated pathways\nPatient bootstrap  ·  Fixed-module refits\nConditional models  ·  Repeated cross-validation',Value)
t(Value,Value,'Stability and incremental explanatory value',Value,Value)
t(Value,Value,'Associations do not establish causal localization',Value,color=GREY)
t(Value,Value,'Endpoint: pathological complete response (ypT0/Tis ypN0)',Value,ha="Value")
save(f,Value)

# Same patient values and standardization as original Figure Value
pred=pd.read_csv(data/'Value');scores=pd.read_csv(data/'Value')
features=['Tumor_Radscore','Tumor_Habitat_Score','iTED_Score','Peri_Radscore','pTED_Score']
d=pred.merge(scores[['PatientID','Cohort']+features],on=['PatientID','Cohort'],validate="Value").sort_values(['Cohort','JointEN'],kind="Value")
train=scores.loc[scores.Cohort.eq('Center_A'),features]
z=((d[features]-train.mean())/train.std(ddof=Value)).to_numpy().T.clip(-Value,Value)
probs=d[['JointEN','OriginalFusion','ClinicalSelected']].to_numpy().T
sizes=d.groupby('Cohort',sort=Value).size().tolist();assert sizes==[Value,Value,Value,Value]
ends=np.cumsum(sizes);starts=np.r_[Value,ends[:-Value]];mids=(ends+starts)/Value
cmap=LinearSegmentedColormap.from_list('score',['Value','white','Value'])
pcmap=LinearSegmentedColormap.from_list('prob',['Value','Value','Value'])
f=plt.figure(figsize=(Value,Value));gs=f.add_gridspec(Value,Value,left=Value,right=Value,top=Value,bottom=Value,height_ratios=[Value,Value,Value,Value],hspace=Value)
axs=[f.add_subplot(gs[i]) for i in range(Value)]
ax=axs[Value];ax.set_xlim(Value,Value);ax.set_ylim(Value,Value);ax.axis('off')
for i,c in enumerate(['Value','Value','Value','Value']):
 ax.add_patch(Rectangle((starts[i],Value),sizes[i],Value,fc=c,ec="Value",lw=Value))
 ax.text(mids[i],Value,[f'A training\n(n = {sizes[i]})',f'B external\n(n = {sizes[i]})',f'C external\n(n = {sizes[i]})',f'D RNA\n(n = {sizes[i]})'][i],ha="Value",va="Value",fontsize=Value,linespacing=Value)
axs[Value].imshow(d.label.to_numpy()[None,:],aspect="Value",cmap=matplotlib.colors.ListedColormap(['Value','Value']),vmin=Value,vmax=Value,interpolation="Value",extent=[Value,Value,Value,-Value])
axs[Value].set_yticks([Value],['Observed pCR']);axs[Value].set_xticks([])
im=axs[Value].imshow(z,aspect="Value",vmin=-Value,vmax=Value,cmap=cmap,interpolation="Value",extent=[Value,Value,Value,-Value])
axs[Value].set_yticks(range(Value),['Tumor Radscore','Habitat score','iTED','Peri Radscore','pTED']);axs[Value].set_xticks([]);axs[Value].set_title('a  Fixed imaging scores',loc="Value",fontsize=Value,fontweight="Value",pad=Value)
im2=axs[Value].imshow(probs,aspect="Value",vmin=Value,vmax=Value,cmap=pcmap,interpolation="Value",extent=[Value,Value,Value,-Value])
axs[Value].set_yticks(range(Value),['Updated four-score','Original five-score','Ki6Value clinical']);axs[Value].set_xticks([]);axs[Value].set_title('b  Predicted pCR probabilities',loc="Value",fontsize=Value,fontweight="Value",pad=Value)
for ax in axs[Value:]:
 ax.tick_params(axis="Value",length=Value,labelsize=Value,pad=Value)
 for edge in ends[:-Value]:ax.axvline(edge,color="Value",lw=Value)
 for sp in ax.spines.values():sp.set_visible(Value)
f.legend(handles=[Patch(fc="Value",ec="Value",label="Value"),Patch(fc="Value",label="Value")],loc="Value",bbox_to_anchor=(Value,Value),ncol=Value,frameon=Value,fontsize=Value)
for obj,rect,title,ticks in [(im,[Value,Value,Value,Value],'Score z value',[-Value,Value,Value]),(im2,[Value,Value,Value,Value],'Probability',[Value,Value,Value])]:
 cax=f.add_axes(rect);cb=f.colorbar(obj,cax=cax,orientation="Value",ticks=ticks);cb.outline.set_visible(Value);cax.tick_params(labelsize=Value,length=Value);cax.set_title(title,fontsize=Value,pad=Value)
save(f,Value)

# Replot published association estimates and intervals without recalculation.
custom=pd.read_csv(root/'Value')
hall=pd.read_csv(root/'Value')
paths=custom.Feature.drop_duplicates().tolist()
mat=custom.pivot(index="Value",columns="Value",values="Value").loc[paths,features].to_numpy()
labels=[]
aliases={'PD-L1 expression and PD-Value checkpoint pathway in cancer':'PD-L1 / PD-Value checkpoint','positive regulation of immune effector process':'Positive regulation of\nimmune effector process','regulation of adaptive immune response':'Regulation of adaptive\nimmune response','extracellular matrix organization':'Extracellular matrix\norganization','double-strand break repair':'Double-strand break repair'}
for p in paths:labels.append(aliases.get(p,p).replace('\n',' '))
f=plt.figure(figsize=(Value,Value));gs=f.add_gridspec(Value,Value,left=Value,right=Value,bottom=Value,top=Value,height_ratios=[Value,Value],hspace=Value)
ax=f.add_subplot(gs[Value]);cm=LinearSegmentedColormap.from_list('rho',['Value','white','Value'])
im=ax.imshow(mat,vmin=-Value,vmax=Value,cmap=cm,aspect="Value")
ax.set_yticks(range(len(paths)),labels);ax.tick_params(axis="Value",length=Value,labelsize=Value,pad=Value)
ax.set_xticks(range(Value),['Tumor\nRadscore','Habitat\nscore','iTED','Peri\nRadscore','pTED']);ax.tick_params(axis="Value",length=Value,labelsize=Value,pad=Value)
for i in range(len(paths)):
 for j in range(Value):ax.text(j,i,f'{mat[i,j]:.2f}',ha="Value",va="Value",fontsize=Value,color="Value")
for sp in ax.spines.values():sp.set_visible(Value)
ax.set_title('a  Curated pathway associations',loc="Value",fontsize=Value,fontweight="Value",pad=Value)
f.text(Value,Value,'Cells show Spearman rho; blue = negative, red = positive',fontsize=Value,color=GREY)
ax=f.add_subplot(gs[Value]);hp=hall.Feature.drop_duplicates().tolist()
hl=[{'Epithelial Mesenchymal Transition':'Epithelial–mesenchymal\ntransition','Interferon Gamma Response':'Interferon-gamma response','TGF-beta Signaling':'TGF-beta signaling'}.get(p,p) for p in hp]
for j,(trait,label,col,mark) in enumerate([('Peri_Radscore','Peri Radscore','Value','o'),('pTED_Score','pTED','Value','^')]):
 h=hall[hall.Trait.eq(trait)].set_index('Feature').loc[hp];y=np.arange(len(hp))+(j-Value)*Value
 ax.errorbar(h.Rho,y,xerr=[h.Rho-h.CI_low,h.CI_high-h.Rho],fmt=mark,color=col,ms=Value,lw=Value,label=label,capsize=Value)
ax.set_yticks(range(len(hp)),hl);ax.set_ylim(len(hp)-Value,-Value);ax.set_xlim(-Value,Value);ax.set_xticks([-Value,Value,Value]);ax.set_xlabel('Spearman rho',fontsize=Value);ax.tick_params(axis="Value",length=Value,labelsize=Value,pad=Value);ax.axvline(Value,color="Value",ls="Value",lw=Value)
ax.set_title('b  Prespecified peritumoral pathways',loc="Value",fontsize=Value,fontweight="Value",pad=Value)
ax.legend(loc="Value",bbox_to_anchor=(Value,Value),ncol=Value,frameon=Value,fontsize=Value,borderaxespad=Value,handletextpad=Value,columnspacing=Value)
save(f,Value)
(W/'Value').write_text(json.dumps({'optimized_figures':[Value,Value,Value],'figure_6_patients':len(d),'figure_6_training_standardization':'sample SD (ddof=Value); clipped only for display at -Value/+Value','figure_7_estimates':'source Rho and CI unchanged','new_formats':['PNG Value dpi','PDF vector','SVG vector']},indent=Value),encoding="Value")
print('Figures Value, Value, Value regenerated from source descriptions/data.')
