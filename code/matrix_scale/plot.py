# 从 S15 和 S17 直接出图，显示同一估计量与患者层区间
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import pandas as pd
from datetime import datetime,timezone
p=Path(sys.argv[1]);out=Path(sys.argv[2])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.unicode_minus':True})
d=pd.concat([pd.read_csv(p/f,sep='\t') for f in ['S15_TCGA.tsv','S17_GEO.tsv']]).set_index(['design','method']).sort_index()
fig=plt.figure(figsize=(7.1,6.95))
ink='#182f40'
def panel(rect,letter,title,items,limits,step):
 a=fig.add_axes(rect);a.set_xlim(*limits);a.set_ylim(len(items)-.5,-.5)
 a.set_yticks([]);a.xaxis.set_major_locator(MultipleLocator(step))
 a.tick_params(axis='x',labelsize=8,color='#adc1ce',length=3,labelcolor=ink)
 a.spines[['left','right','top']].set_visible(False);a.spines['bottom'].set_color('#adc1ce')
 a.grid(axis='x',color='#d6e2e9',lw=.55,zorder=0)
 if limits[0]<0:a.axvline(0,color='#8297a4',lw=.9)
 tr=a.get_yaxis_transform()
 a.text(-.87,-1.04,letter,fontsize=12,fontweight='bold',color='#0c6470',transform=tr,va='center')
 a.text(-.77,-1.04,title,fontsize=10,fontweight='bold',color=ink,transform=tr,va='center')
 a.text(1.045,-1.04,'Δρ  (95% CI)',fontsize=9,fontweight='bold',color=ink,transform=tr,va='center')
 for i,(key,lab,col,style) in enumerate(items):
  row=d.loc[(key,'ssGSEA')]
  x,l,h=row.estimate,row.estimate_low,row.estimate_high
  a.plot([l,h],[i,i],color=col,lw=1.4,solid_capstyle='round')
  a.plot(x,i,marker=style,color=col,ms=5)
  a.text(-.87,i,lab,color=ink,transform=tr,va='center',fontsize=8.7)
  a.text(1.045,i,f'{x:.3f} ({l:.3f} to {h:.3f})'.replace('-','−'),fontsize=8.5,color=ink,va='center',transform=tr)
 a.set_xlabel('Core minus programme correlation (Δρ)',color=ink,labelpad=4,fontsize=8.5)
blue='#225b8a';teal='#007665';orange='#bd532c'
panel([.366,.63,.384,.29],'A','TCGA-SKCM  /  Score and reference sources',[
 ('C_X','cBioPortal score, Xena reference',ink,'D'),('C_C','cBioPortal only, 20,339 rows',blue,'o'),('X_X','Xena only, 60,660 rows',teal,'s'),('shared_C_C','cBioPortal only, 19,016 shared',blue,'o'),('shared_X_X','Xena only, 19,016 shared',teal,'s')],(.18,.62),.1)
panel([.366,.097,.384,.35],'B','GEO  /  Expression scale',[(tag+'_'+sc,tag+'    '+lb,c,m) for tag,c,m in [('GSE65904',blue,'o'),('GSE46517',orange,'s')] for sc,lb in [('v17','log₂(x + 1)'),('log2x','log₂(x)'),('deposited','Submitted intensity')]],(-.2,.68),.2)
with out.with_suffix('.pdf').open('xb') as h:fig.savefig(h,format='pdf',metadata={'CreationDate':datetime(2026,12,16,tzinfo=timezone.utc)})
with out.with_suffix('.png').open('xb') as h:fig.savefig(h,format='png',dpi=144)

