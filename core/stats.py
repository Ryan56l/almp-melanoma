"""预设四格差与校验，数据载入另行实现。"""
import numpy as np,pandas as pd
from scipy.stats import rankdata
seed={'M':191301,'C':191302,'S':191303}
def scores(x,ids,g,mask):
    y=x[mask];k=ids[mask];n,p=y.shape
    ll=[np.flatnonzero(np.isin(k,list(v))) for v in g.values()]
    size=np.array(list(map(len,ll)));assert np.array_equal(size,list(map(len,g.values())))
    flat=np.concatenate(ll);starts=np.r_[0,size.cumsum()[:-1]]
    def group(x0):return np.add.reduceat(x0,starts)
    out=np.empty((4,p,len(ll)))
    for i,v in enumerate(y.T):
        r=rankdata(v);a=r.astype(int);order=np.argsort(-a,kind='stable')
        pos=np.empty_like(order);pos[order]=np.arange(n,0,-1)
        def ss(u,w):
            return (group(u*w)/group(w)-(n*(n+1)/2-group(u))/(n-size))/n
        w=a[flat]**.25
        out[:,i,:]=[ss(pos[flat],w),ss(r[flat],w),ss(r[flat],np.ones(len(flat))),group(v[flat])/size]
    return out
def top(x,k):
    v=np.argsort(-x,kind='stable',axis=0)
    sel=np.zeros_like(x,dtype=bool);np.put_along_axis(sel,v[:k],True,axis=0)
    j=np.arange(x.shape[1])
    return sel,x[v[k-1],j]==x[v[k],j]
def analysis(v,k):
    a,t,b,r=[top(x,k)[0] for x in v]
    ties=np.logical_or.reduce([top(x,k)[1] for x in v])
    diff=lambda l,m:(l&~m).sum(axis=0)
    d0,d1,d2,d3=diff(a,b),diff(t,b),diff(a,r),diff(t,r)
    m1=diff(a,t);m2=diff(b,r)
    ds=t.astype(int)-a;dr=r.astype(int)-b;u=ds*dr
    same=(u>0).sum(axis=0);opp=(u<0).sum(axis=0)
    j=d1+d2-d0-d3
    e=np.zeros(len(j))
    for z in [a&b,a&~b,~a&b,~a&~b]:
        e+=(ds*z).sum(axis=0)*(dr*z).sum(axis=0)/np.maximum(1,z.sum(axis=0))
    assert np.array_equal(j,same-opp)
    assert np.all(np.abs(j)<=2*np.minimum(m1,m2))
    return pd.DataFrame(dict(D00=d0/k,D10=d1/k,D01=d2/k,D11=d3/k,G0=(d0-d1)/k,G1=(d2-d3)/k,J=j/k,
            joint=(d0-d3)/k,reverse0=(d0-d2)/k,reverse1=(d1-d3)/k,moveS=m1/k,moveR=m2/k,
            bound=2*np.minimum(m1,m2)/k,expected=e/k,residual=(j-e)/k,same=same,opposite=opp,
            J_positive=j>0,flip=(d0<d1)&(d2>d3),tie=ties))
def perm(v,k,c):
    a,t,b,r=[top(x,k)[0].astype(int) for x in v]
    s=t-a;z=r-b
    rng=np.random.default_rng(seed[c]+100)
    return np.array([(s*z[rng.permutation(len(s))]).sum()/(k*s.shape[1]) for i in range(2000)])
def boot(v,k,c):
    names=['D00','D10','D01','D11','G0','G1','J','joint','reverse0','reverse1']
    x=np.hstack(v);n=len(x);g=v[0].shape[1]
    ix=np.argsort(-x,axis=0,kind='stable');back=np.argsort(ix,axis=0)
    def stat(w):
        counts=np.take_along_axis(w[ix].cumsum(axis=0),back,axis=0)
        a,t,b,r=np.split(np.clip(k-counts+w[:,None],0,w[:,None]),4,axis=1)
        d=lambda i,j:np.abs(i-j).sum()/(2*k*g)
        f,h,l,m=d(a,b),d(t,b),d(a,r),d(t,r)
        return [f,h,l,m,f-h,l-m,h+l-f-m,f-m,f-l,h-m]
    rng=np.random.default_rng(seed[c])
    base=stat(np.ones(n,int));assert np.allclose(base,analysis(v,k)[names].mean())
    trials=[]
    for i in range(5000):
        w=rng.multinomial(n,np.ones(n)/n)
        z=stat(w)
        if i<5:
            inds=np.repeat(np.arange(n),w)
            assert np.allclose(z,analysis([a[inds] for a in v],k)[names].mean())
        trials.append(z)
    q=np.quantile(trials,[.025,.975,.05/6,1-.05/6],axis=0)
    out=pd.DataFrame(dict(metric=names,estimate=base,lo=q[0],hi=q[1],simlo=q[2],simhi=q[3]))
    out.loc[~out.metric.isin(['J','G0','G1']),['simlo','simhi']]=np.nan
    return out
