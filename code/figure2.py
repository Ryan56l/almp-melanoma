import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np,sys
from pathlib import Path
base=Path(__file__).resolve().parents[1]/'supplementary'
out=Path(sys.argv[1]);out.mkdir()
a=pd.read_csv(base/'S22.tsv',sep='\t')
d=pd.read_csv(base/'S15_TCGA.tsv',sep='\t')
d=d[d.method=='ssGSEA'].set_index('design')
plt.rcParams.update({'font.family':'Arial','font.size':9,'pdf.fonttype':42,'text.color':'#193248','axes.labelcolor':'#193248'})
f,ax=plt.subplots(3,1,figsize=(7.1,8.1),gridspec_kw={'height_ratios':[1,1,1.3]})
f.subplots_adjust(left=.26,right=.96,top=.945,bottom=.08,hspace=.79)
blue,red,green,ink='#136986','#B95023','#00816E','#193248'
def panel(j,title,xlab):
 g=ax[j];g.spines[['top','left','right']].set_visible(False);g.tick_params(length=0,pad=5)
 g.set_axisbelow(True);g.grid(axis='x',color='#E0E8EB',lw=.65)
 g.text(-.33,1.20,'ABC'[j]+'   '+title,transform=g.transAxes,weight='bold',size=11)
 g.set_xlabel(xlab,labelpad=6)
g=ax[0];panel(0,'Matrix source and ranking background','Core minus programme correlation (Δρ)')
for i,k in enumerate(['C_C','X_X','shared_C_C','shared_X_X']):
 row=d.loc[k];v=row.estimate
 g.plot([row.estimate_low,row.estimate_high],[3-i]*2,color=[blue,red][i%2],lw=1.6)
 g.plot(v,3-i,'o',color=[blue,red][i%2],ms=5)
 g.text(.607,3-i,f'{v:.3f}',va='center',size=9)
g.set_yticks(range(3,-1,-1),['cBioPortal  ·  native','Xena  ·  native','cBioPortal  ·  shared','Xena  ·  shared']);g.set_ylim(-.55,3.55);g.set_xlim(.18,.67);g.axhline(1.5,color='#cdd9de',lw=.8)
g=ax[1];panel(1,'Fixed gene sets in Xena','Spearman correlation with fibroblast-related RNA')
for i,(k,l,c) in enumerate(zip(['core','full','EMT_clean','ECM_clean'],['Core (22)','Programme (302)','EMT (193)','ECM (313)'],[blue,red,green,ink])):
 v=a[a.metric==k].estimate.values
 g.plot(v[[0,-1]],np.full(2,3-i),color=c,lw=1.6)
 g.scatter(v[0],3-i,marker='o',s=36,facecolor='white',edgecolor=c,zorder=3)
 g.scatter(v[-1],3-i,marker='|',s=85,color=c,zorder=4)
g.set_yticks(range(3,-1,-1),['Core (22)','Programme (302)','EMT (193)','ECM (313)']);g.set_xlim(0,1);g.set_ylim(-.65,3.6)
g=ax[2];panel(2,'Paired changes from the full Xena background','Change in correlation or in Δρ')
g.axvline(0,color='#667784',lw=.8)
for j,(b,c,m) in enumerate(zip(['Variable','Shared','Strict'],[blue,red,green],['o','s','^'])):
 for i,k in enumerate(['core','full','EMT_clean','ECM_clean','delta302']):
  row=a[(a.background==b)&(a.metric==k)].iloc[0];y=4-i+.22*(1-j)
  g.plot([row.change_low,row.change_high],[y,y],color=c,lw=1)
  g.plot(row.change,y,m,color=c,ms=4,label=b if i==0 else None)
g.set_yticks(range(4,-1,-1),['Core','Programme','EMT','ECM','Core − programme']);g.set_ylim(-.6,4.6)
g.legend(frameon=False,ncol=3,loc='upper right',bbox_to_anchor=(1.03,1.12),fontsize=8,handletextpad=.25,columnspacing=.7)
from PIL import Image
import io
buf=io.BytesIO()
f.savefig(buf,format='tiff',dpi=600)
Image.open(buf).convert('RGB').save(out/'Fig2.tiff',compression='tiff_lzw',dpi=(600,600))
f.savefig(out/'Fig2.png',dpi=120)
