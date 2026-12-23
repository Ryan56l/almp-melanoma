"""配对病例加权重抽样；逐一核对实质重复病例算法。"""
import numpy as np,pandas as pd,sys,importlib
import pairing as j
import scoring as q
names=('D002 D102 D012 D112 G02 G12 J2 joint2 D003 D103 D013 D113 G03 G13 J3 joint3 T change_G0 change_G1 change_H turnover_A turnover_B').split()
def get(c):
    data=np.load(j.P/c/'scores.npz')
    return [data[n][0] for n in ['a','b','a2','b2','a3','b3']]
def boot(c):
    v=get(c)
    n,g=v[0].shape
    k=int(np.ceil(n*.2))
    ix=np.argsort(-np.hstack(v),axis=0,kind='stable')
    back=np.argsort(ix,axis=0)
    def stat(w):
        counts=np.take_along_axis(w[ix].cumsum(axis=0),back,axis=0)
        a,b,l,m,r,s=np.split(np.clip(k-counts+w[:,None],0,w[:,None]),6,axis=1)
        def d(t,p):return np.abs(t-p).sum()/(2*k*g)
        z=d(a,b)
        def part(i,f):
            u,h,w0=d(i,b),d(a,f),d(i,f)
            return np.array([z,u,h,w0,z-u,h-w0,u+h-z-w0,z-w0])
        p,t=part(l,m),part(r,s)
        return np.concatenate((p,t,(t-p)[[6,4,5,7]],[d(l,r),d(m,s)]))
    def check(w):
        v0=np.repeat(np.arange(n),w)
        assert np.allclose(stat(w),q.calc([z[v0] for z in v],k)[names].mean())
    unit=np.ones(n,int)
    check(unit)
    base=stat(unit)
    rng=np.random.default_rng(j.seed[c])
    y=[]
    for i in range(5000):
        w=rng.multinomial(n,np.ones(n)/n)
        if i<5:check(w)
        y.append(stat(w))
    v1,v2,l,r=np.quantile(y,[.025,.975,.05/6,1-.05/6],axis=0)
    d=pd.DataFrame(dict(study=c,metric=names,estimate=base,lo=v1,hi=v2,adjlo=l,adjhi=r,bootstrap_mean=np.mean(y,axis=0)))
    d.loc[d.metric!='T',['adjlo','adjhi']]=np.nan
    print(d[d.metric.isin(['T','change_H','G03','G13'])].round(6).to_string(index=False))
    j.out(d,j.P/c/'intervals.tsv')
    with (j.P/c/'draws.npz').open('xb') as f:np.savez_compressed(f,draws=np.array(y),names=names)
