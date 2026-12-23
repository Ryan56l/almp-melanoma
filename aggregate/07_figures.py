"""用汇总表逐图排版，数据均取自稿件结果。新目录输出，避免覆盖前次图。"""
from pathlib import Path
import numpy as np,pandas as pd,sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
P=Path(__file__).resolve().parent
dest=P/(sys.argv[1] if len(sys.argv)>1 else 'figures')
dest.mkdir()
navy='#163752';teal='#087D76';orange='#C35418';grey='#597081';light='#C6D4DD';pale='#EAF0F3';ink='#152B3D';gold='#EBA657'
cs='PKR'
names=['Pancreas','Kidney','Colorectum']
plt.rcParams.update({'font.family':'Arial','font.size':9,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':light,'axes.linewidth':.6,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.axisbelow':True,'axes.labelsize':9,'axes.titlesize':10,'axes.titleweight':'bold','xtick.labelsize':8.5,'ytick.labelsize':9,'ytick.major.size':0,'xtick.major.size':2.5,'legend.frameon':False,'legend.fontsize':8.5,'figure.facecolor':'white','savefig.facecolor':'white','axes.unicode_minus':True})
def read(path):return pd.read_csv(P/(path+'.tsv'),sep='\t')
def f2(n):return read('f2/'+n)
path=read('results/paths')
bc=path.query('cut==20 and path=="BC"')
sumt=f2('summary_pp').set_index('study').loc[list(cs)]
sens=f2('sensitivity_all').set_index(['study','method'])
def plot(h):
    return plt.figure(figsize=(7.46,h))
def title(fig,y,t,x=.025):fig.text(x,y,t,weight='bold',fontsize=11.2,va='center')
def key(fig,x,y,items,cols=3):
    fig.legend(handles=[Patch(facecolor=c,label=t) for c,t in items],ncol=cols,loc='center left',bbox_to_anchor=(x,y),columnspacing=1.7,handlelength=1.2,handleheight=1,borderaxespad=0)
def axx(f,rect,rng,step,lab,labels=True):
    ax=f.add_axes(rect)
    ax.set_xlim(*rng);ax.xaxis.set_major_locator(MultipleLocator(step));ax.set_xlabel(lab,labelpad=4)
    ax.set_ylim(2.5,-.5);ax.set_yticks(range(3),names if labels else ['']*3)
    ax.grid(axis='x',color=pale,lw=.75)
    return ax
def finish(fig,n):
    from PIL import Image
    import io
    b=io.BytesIO();fig.savefig(b,format='png',dpi=600)
    im=Image.open(b).convert('RGB')
    with (dest/(n+'.tif')).open('xb') as fh:im.save(fh,format='TIFF',compression='tiff_lzw',dpi=(600,600))
    with (dest/(n+'.png')).open('xb') as fh:fig.savefig(fh,format='png',dpi=118)
    print(n,im.size,(dest/(n+'.tif')).stat().st_size)
    plt.close(fig)
def fig1():
    f=plot(6.55)
    title(f,.965,'A   How often did the shared count stay the same?')
    key(f,.128,.907,[(orange,'Same count, different cases'),(teal,'Same count, same cases'),(light,'Different count')])
    a=axx(f,[.159,.675,.79,.187],(0,50),10,'Hallmark signatures (out of 50)')
    for i,c in enumerate(cs):
        d=bc[bc.project==c];x=0
        for t,col in zip([d.hidden.sum(),(d.equal&~d.hidden).sum(),(~d.equal).sum()],[orange,teal,light]):
            a.barh(i,t,left=x,color=col,height=.6)
            if t:a.text(x+t/2,i,str(t),color='white' if col!=light else navy,va='center',ha='center',weight='bold',fontsize=8.6)
            x+=t
    title(f,.557,'B   With the same count, what fraction of shared cases remained?')
    a=axx(f,[.159,.32,.79,.191],(0,105),20,'Original shared cases retained (%)')
    for i,c in enumerate(cs):
        d=bc.query('project==@c and equal==True').sort_values('retention')
        # 同一横坐标或相邻极近的点分层，横坐标始终为精确留存率。
        # 检查各项目全部签名，不得漏掉低留存率的点。
        assert len(d)==(19,17,16)[i]
        assert d.retention.between(0,1).all()
        if c=='R':
            low=d.loc[d.signature=='HALLMARK_ESTROGEN_RESPONSE_EARLY','retention']
            assert len(low)==1 and np.isclose(low.iloc[0],1/7)
        placed=[]
        for r in sorted(100*d.retention):
            for offset in [0,-.16,.16,-.32,.32,-.48,.48]:
                if all((r-x)**2+(7.45*(offset-y))**2>1.175**2 for x,y in placed):break
            else:
                raise ValueError('Overlapping points in Fig 1B')
            assert a.get_xlim()[0]<=r<=a.get_xlim()[1] and -.5<i+offset<2.5
            placed.append((r,offset))
            a.scatter(r,i+offset,color=orange if r<100 else teal,s=18,edgecolors='white',linewidth=.4,clip_on=False)
        a.text(1,i,f'{len(d)} sets',ha='left',va='center',fontsize=8.5,color=grey)
    title(f,.2,'C   COAGULATION signature, selected as an illustration')
    labs=['Project','Shared before','Retained','Left','Entered','Shared after']
    locs=[.031,.316,.49,.624,.754,.893]
    for z,x in enumerate(locs):f.text(x,.148,labs[z],ha='center' if z else 'left',weight='bold',fontsize=9)
    for i,c in enumerate(cs):
        r=bc[(bc.project==c)&bc.signature.str.endswith('COAGULATION')].iloc[0]
        for z,(x,t) in enumerate(zip(locs,[names[i],r.old,r.stable,r.lost,r.added,r.new])):
            f.text(x,.108-i*.039,str(t),ha='center' if z else 'left',color=teal if z==2 else orange if z in [3,4] else ink,fontsize=9)
    finish(f,'Fig1')
def fig2():
    f=plot(5.65)
    title(f,.953,'A   Disagreement under four combinations of ranking backgrounds')
    for i,c in enumerate(cs):
        r=sens.loc[c,'main']
        x=.21+i*.259
        f.text(x+.109,.89,names[i],ha='center',fontsize=10,weight='bold')
        for col,nm in enumerate(['Pair','Three-way']):
            f.text(x+.054+.11*col,.837,nm,ha='center',fontsize=8.5)
            for j,m in enumerate(['00','10','01','11']):
                y=.756-j*.064
                if i+col==0:f.text(x-.017,y,['Neither','Workflow 1 only','Workflow 2 only','Both workflows'][j],ha='right',va='center')
                value=100*r['D'+m+str(col+2)]
                f.add_artist(plt.Rectangle((x+.11*col,y-.03),.107,.06,transform=f.transFigure,fc=mpl.colormaps['Blues'](.11+.78*(value-10)/20),ec='none'))
                f.text(x+.054+.11*col,y,f'{value:.2f}%',color='white' if value>24 else ink,va='center',ha='center')
        for l in range(2):f.text(x+.054+.11*l,.498,f"{r['J'+str(2+l)]*100:.2f}",ha='center',color=teal,weight='bold')
    f.text(.193,.498,'Interaction J (pp)',ha='right',color=teal,weight='bold')
    title(f,.41,'B   Change in interaction when the third inventory was used')
    a=axx(f,[.16,.125,.54,.223],(0,30),5,'Interaction increment T (percentage points)')
    a.axvline(5,ls='--',c=grey,lw=1.1)
    for i,(_,r) in enumerate(sumt.iterrows()):
        lo,hi=r.T_adjusted_low,r.T_adjusted_high
        a.plot([lo,hi],[i,i],c=navy,lw=1.6)
        a.scatter(r['T'],i,c=teal,s=54,zorder=3,edgecolor='white')
        a.text(31,i,f"{r['T']:.2f}  [{lo:.2f}, {hi:.2f}]",ha='left',va='center')
    finish(f,'Fig2')
def fig3():
    f=plot(5.94);title(f,.952,'A   Two changes in a defined order')
    for i,(s,t,msg) in enumerate([('A','Pairwise ranking pool','Pairwise members'),('B','Pairwise ranking pool','Three-way members'),('C','Three-way ranking pool','Three-way members')]):
        x=.17+.33*i
        f.text(x,.867,s,weight='bold',fontsize=12,ha='center')
        f.text(x,.818,t,ha='center',color=teal if i==2 else navy)
        f.text(x,.775,msg,ha='center',color=orange if i>=1 else navy)
        if i<2:f.add_artist(mpl.patches.FancyArrowPatch((x+.085,.88),(x+.243,.88),transform=f.transFigure,arrowstyle='-|>',mutation_scale=12,fc=grey,ec=grey))
    title(f,.693,'B   Mean turnover across the two workflows and 50 signatures')
    key(f,.1,.631,[(orange,'A to B   Members only'),(teal,'B to C   Background only'),(navy,'A to C   Both changes')])
    a=axx(f,[.157,.142,.755,.431],(0,28),5,'Mean fraction of the selected list replaced (%)')
    d=read('results/intervals').set_index(['project','metric'])
    for i,c in enumerate(cs):
        for j,(key0,col) in enumerate(zip(['AB_turn','BC_turn','AC_turn'],[orange,teal,navy])):
            r=d.loc[c,key0];y=i+.232*(j-1)
            a.plot([r.lo95,r.hi95],[y,y],lw=1.45,c=col)
            a.scatter(r.estimate,y,s=39,marker=['s','o','D'][j],c=col,zorder=3)
            a.text(r.hi95+.57,y,f'{r.estimate:.2f}',va='center',color=col,weight='bold',fontsize=8.4)
    finish(f,'Fig3')
def fig4():
    f=plot(4.48);title(f,.94,'Equal-size rankings with different background genes')
    key(f,.102,.84,[(grey,'Uniform sampling'),(teal,'Rank and detection matched'),(orange,'Observed inventory')])
    a=axx(f,[.16,.182,.77,.56],(0,25),5,'Interaction increment over the pairwise ranking pool (percentage points)')
    for i,c in enumerate(cs):
        z=f2(c+'/masks');u=sumt.loc[c,'J2']
        for j,(m,col) in enumerate(zip(['uniform','matched','true'],[grey,teal,orange])):
            p=z.loc[z['mask']==m,'J']*100-u;y=i+.24*(j-1)
            lo,hi=p.quantile([.025,.975])
            a.plot([lo,hi],[y,y],color=col,lw=2.3,solid_capstyle='round')
            a.scatter(p.mean(),y,c=col,s=40,marker=['s','o','D'][j],zorder=3)
            a.text(hi+.62,y,f'{p.mean():.2f}',fontsize=8.7,va='center',color=col,weight='bold')
    finish(f,'Fig4')
def fig5():
    f=plot(6.6);title(f,.958,'A   Gain from changing workflow 1 when workflow 2 was held fixed or updated')
    key(f,.127,.905,[(orange,'Workflow 2 kept the pairwise pool'),(teal,'Workflow 2 used the three-way pool')],2)
    a=axx(f,[.16,.591,.79,.254],(-15,12),3,'Gain in agreement (percentage points)')
    a.axvline(0,c=grey,lw=.9)
    d=f2('direct_all').set_index(['study','metric'])
    for i,c in enumerate(cs):
        for j,col in enumerate([orange,teal]):
            r=d.loc[c,'F'+str(j)]*100;y=i+(j-.5)*.37
            a.plot([r.lo,r.hi],[y,y],lw=1.4,c=col)
            a.scatter(r.estimate,y,color=col,s=34,marker='o' if j else 's',zorder=3)
            a.text((r.hi+.5) if j else (r.lo-.5),y,f'{r.estimate:+.2f}',ha='left' if j else 'right',va='center',fontsize=8.5,color=col)
    title(f,.47,'B   Sensitivity of the primary interaction increment')
    v=['main','wide','top10','top50','midrank','unweighted','reverse','mean']
    labels=['Main analysis','Wider inventory','Top 10%','Top 50%','Mean tie position','Unweighted rank','Reverse case ties','Mean expression']
    for i,c in enumerate(cs):
        a=f.add_axes([.242+.246*i,.099,.209,.299]);a.set_ylim(7.6,-.6);a.set_xlim(-1,31);a.set_xticks([0,10,20,30]);a.grid(axis='x',color=pale)
        a.set_title(names[i],pad=5,fontsize=9.6)
        a.set_yticks(range(len(v)),labels if i==0 else ['']*len(v))
        for j,m in enumerate(v):
            r=sens.loc[c,m]['T']*100
            a.plot([0,r],[j,j],color=light,lw=2.5)
            a.scatter(r,j,color=teal if j==0 else navy,marker='D' if j==0 else 'o',s=26,zorder=4,clip_on=False)
    f.text(.59,.021,'Interaction increment T (percentage points)',ha='center')
    finish(f,'Fig5')
def sup():
    f=plot(8.72)
    title(f,.97,'Shared cases retained and change in shared count for all 50 Hallmark signatures')
    f.text(.025,.938,'Each cell gives retained / originally shared cases and the signed count change. Shading marks equal counts with turnover.',fontsize=8.35)
    z=bc.pivot(index='signature',columns='project',values=['stable','old','new','hidden']).sort_index()
    for x,t in zip([.024,.495,.695,.893],['Hallmark signature']+names):
        f.text(x,.905,t,ha='left' if x<.1 else 'center',weight='bold',fontsize=8.7)
    for i,(s,r) in enumerate(z.iterrows()):
        y=.882-i*.01742
        if i%2==0:f.add_artist(plt.Rectangle((.021,y-.0083),.96,.0167,transform=f.transFigure,fc='#F1F5F7',ec='none'))
        f.text(.025,y,s[9:].replace('_',' '),va='center',fontsize=8)
        for j,c in enumerate(cs):
            x=.495+j*.199
            if r['hidden',c]:f.add_artist(plt.Rectangle((x-.091,y-.0083),.18,.0167,transform=f.transFigure,fc='#FFE1C8',ec='none'))
            f.text(x-.024,y,f"{r['stable',c]} / {r['old',c]}",ha='center',va='center',fontsize=8)
            b=r['new',c]-r['old',c]
            f.text(x+.051,y,f'{b:+d}' if b else '0',ha='center',va='center',fontsize=8,color=teal if b>0 else orange if b<0 else navy)
    finish(f,'S1_Fig')
if __name__=='__main__':
    for q in [fig1,fig2,fig3,fig4,fig5,sup]:q()
