"""同一病例排序一次，以累积保留行数重建各等量背景的秩和并列处理。"""
import numpy as np,pandas as pd,importlib,sys,time,hashlib
import pairing as j
h=j.h
def make(c,g,u,t,r,s):
    m=np.isin(u,list(set.union(*g.values())))
    a=np.isin(u,t)
    assert a[m].all()
    lev=np.searchsorted(np.quantile(r[~m],np.arange(1,10)/10),r,side='left')*5+np.minimum(4,(s*5).astype(int))
    v=[a]
    bal=[]
    for i in range(2):
        rng=np.random.default_rng(j.seed[c]+100+100*i)
        levels=lev if i else np.zeros(len(u),int)
        z=np.repeat(m[None,:],199,axis=0)
        for value in sorted(set(levels[~m])):
            pool=np.flatnonzero((levels==value)&~m)
            n=int(a[pool].sum())
            bal.append([i,value,len(pool),n])
            if n:
                for b in z:b[rng.choice(pool,n,replace=False)]=True
            assert np.all(z[:,pool].sum(axis=1)==n)
        v.extend(z)
    v=np.array(v)
    assert (v.sum(axis=1)==len(t)).all() and v[:,m].all()
    return v,pd.DataFrame(bal,columns=['matched','stratum','pool','retained'])
def fast(x,ids,g,u,mm):
    loc=np.isin(ids,u)
    ix=np.searchsorted(u,ids[loc])
    mask=np.ascontiguousarray(mm[:,ix].T,dtype=np.uint8)
    k=ids[loc]
    n=int(mm[0].sum())
    ll=[np.flatnonzero(np.isin(k,list(v))) for v in g.values()]
    size=np.array(list(map(len,ll)))
    assert np.array_equal(size,list(map(len,g.values())))
    flat=np.concatenate(ll)
    starts=np.r_[0,size.cumsum()[:-1]]
    res=np.empty((len(mm),x.shape[1],len(ll)))
    cum=np.zeros((len(mm),len(u)+1),np.int32)
    def group(a):return np.add.reduceat(a,starts,axis=1)
    for i,v in enumerate(x[loc].T):
        o=np.argsort(-v,kind='stable')
        y=v[o]
        idx=np.empty_like(o)
        idx[o]=np.arange(len(o))
        pos=idx[flat]
        shift=np.r_[True,y[1:]!=y[:-1]]
        bounds=np.r_[np.flatnonzero(shift),len(y)]
        block=np.cumsum(shift)[pos]-1
        A,B=bounds[block],bounds[block+1]
        # 分批以减少内存占用，依原表顺序处理并列。
        for p in range(0,len(mm),50):
            sl=slice(p,p+50)
            r=cum[sl]
            np.cumsum(np.ascontiguousarray(mask[o,sl].T),axis=1,dtype=np.int32,out=r[:,1:])
            z=n+1-r[:,pos+1]
            rank=(2*n+1-r[:,A]-r[:,B])//2
            assert (rank>=1).all()
            w=rank**.25
            res[sl,i,:]=(group(z*w)/group(w)-(n*(n+1)/2-group(z))/(n-size))/n
        if i%40==0:print('完成患者序号',i,flush=True)
    errs=[]
    for ix in sorted(set([0,1,len(mm)//2,len(mm)//2+1,len(mm)-1])):
        raw=h.scores(x,ids,g,np.isin(ids,u[mm[ix]]))[0]
        err=np.abs(raw-res[ix]).max()
        assert err<1e-12 and np.array_equal(h.top(raw,int(np.ceil(.2*x.shape[1])))[0],h.top(res[ix],int(np.ceil(.2*x.shape[1])))[0])
        errs.append(err)
    return res,max(errs)
def run(c):
    x,a,y,b,u,t,w,r,s,g=j.get(c)
    mm,bal=make(c,g,u,t,r,s)
    print(c,'启动',mm.shape,flush=True)
    k=int(np.ceil(.2*x.shape[1]))
    aa=h.scores(x,a,g,np.ones(len(x),bool))[0]
    bb=h.scores(y,b,g,np.ones(len(y),bool))[0]
    z,ea=fast(x,a,g,u,mm)
    l,eb=fast(y,b,g,u,mm)
    stat=['D00','D10','D01','D11','G0','G1','J','joint','moveS','moveR']
    rec=[]
    for i,(q,f) in enumerate(zip(z,l)):
        v=h.analysis([aa,q,bb,f],k)
        d=dict(study=c,mask='true' if i==0 else ('uniform' if i<=199 else 'matched'),index=i,sha256=hashlib.sha256(u[mm[i]].astype('<i8').tobytes()).hexdigest(),mean_rank=r[mm[i]].mean(),nonzero=s[mm[i]].mean(),max_error=max(ea,eb))
        rec.append({**d,**v[stat].mean().to_dict()})
    out=pd.DataFrame(rec)
    print(c,out.groupby('mask').J.agg(['mean','std','min','max']))
    j.out(out,j.P/c/'masks.tsv')
    j.out(bal,j.P/c/'balance.tsv')
