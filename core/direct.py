"""事后计算从两方到三方的直接干预及其与主终点的联系。"""
import sys,importlib,numpy as np,pandas as pd
from scipy.stats import rankdata
import pairing as j
import scoring as q
import resampling as z
h=j.h
def subset(c):
    x,a,y,b,u,*_=j.get(c)
    n=x.shape[1]
    def r(w,d):
        ix=np.isin(d,u)
        z=rankdata(w[ix][pd.Index(d[ix]).get_indexer(u)],axis=0)
        z-=z.mean(axis=1,keepdims=True)
        return z/np.linalg.norm(z,axis=0)
    sim=r(x,a).T@r(y,b)
    keep=(sim.argmax(0)==np.arange(n))&(sim.argmax(1)==np.arange(n))
    rows={'all':np.ones(n,bool),'fingerprint':keep}
    if c!='R':
        code,prefix,hist={'P':('PDA','pdac','Ductal adenocarcinoma'),'K':('CCRCC','ccrcc','Clear cell renal cell carcinoma')}[c]
        a,b=[{t[:-2] for t in pd.read_csv(next(j.D.glob(w+'-'+prefix+'*gz')),sep='\t',nrows=0).columns if t.endswith(k)} for w,k in [('bcm','_T'),('washu','-T')]]
        tab=pd.read_csv(next(j.D.glob('mssm*gz')),sep='\t',usecols=['case_id','tumor_code','baseline/histologic_type'])
        t=tab[tab.tumor_code==code].set_index('case_id').loc[sorted(a&b),'baseline/histologic_type']
        assert len(t)==n
        print(c,t.value_counts().to_dict())
        rows['histology']=t.to_numpy()==hist
    return rows
def direct(v,k):
    a,b,a2,b2,a3,b3=v
    d=h.analysis([a2,a3,b2,b3],k)
    e=q.calc(v,k)
    def f(x):return h.top(x,k)[0].astype(int)
    ax,bx,ay,by=f(a2)-f(a),f(b2)-f(b),f(a3)-f(a2),f(b3)-f(b2)
    d['xy']=(ax*by).sum(axis=0)/k
    d['yx']=(ay*bx).sum(axis=0)/k
    d['T']=e['T']
    assert np.allclose(d['J']+d.xy+d.yx,e['T']) and np.allclose(d.joint,e.change_H)
    return d
def boot(v,k,c):
    a,b,a2,b2,a3,b3=v
    n=len(a)
    j.h.seed[c]=j.seed[c]
    d=h.boot([a2,a3,b2,b3],k,c).drop(columns=['simlo','simhi'])
    d['study']=c
    d['metric']=d.metric.replace(dict(G0='F0',G1='F1',J='L',joint='change_H'))
    return d
def run(c):
    v=z.get(c)
    n,g=v[0].shape
    k=int(np.ceil(n*.2))
    d=direct(v,k)
    intervals=boot(v,k,c)
    assert np.isclose(intervals.loc[intervals.metric=='L','estimate'].iloc[0],d.J.mean())
    print(c,intervals.iloc[4:8].round(5).to_string(index=False))
    out=[]
    for name,t in subset(c).items():
        r=direct([s[t] for s in v],int(np.ceil(t.sum()*.2)))
        out.append(dict(study=c,group=name,n=int(t.sum()),T=r['T'].mean(),L=r.J.mean(),cross1=r.xy.mean(),cross2=r.yx.mean(),F0=r.G0.mean(),F1=r.G1.mean(),H_change=r.joint.mean(),same=r.same.sum(),opposite=r.opposite.sum()))
    rng=np.random.default_rng(j.seed[c]+300)
    num=int(np.ceil(n*.8))
    kb=int(np.ceil(num*.2))
    def one(ix):
        a,b,l,m,r,s=[h.top(w[ix],kb)[0].astype(int) for w in v]
        return (((r-a)*(s-b)-(l-a)*(m-b)).sum())/(kb*g)
    sim=[one(np.sort(rng.choice(n,num,replace=False))) for i in range(1000)]
    lo,mid,hi=np.quantile(sim,[.025,.5,.975])
    t=d['T'].to_numpy()
    loo=(t.sum()-t)/(g-1)
    stability=pd.DataFrame([dict(study=c,positive=sum(t>1e-9),negative=sum(t< -1e-9),neutral=sum(abs(t)<=1e-9),loo_min=loo.min(),loo_max=loo.max(),subset_n=num,sub025=lo,sub50=mid,sub975=hi)])
    j.out(intervals,j.P/c/'direct.tsv')
    j.out(pd.DataFrame(out),j.P/c/'subgroups.tsv')
    j.out(stability,j.P/c/'stability.tsv')
