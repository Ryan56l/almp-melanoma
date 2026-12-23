"""主结果、次要指标和预设方法学敏感性。"""
import sys,importlib,numpy as np,pandas as pd
import pairing as j
h=j.h
def rdata(d,x,ids,g,y):
    d.mkdir(parents=True,exist_ok=False)
    idx=[0,x.shape[1]//2,x.shape[1]-1]
    for name,data in [('matrix',x[:,idx]),('expected',y[idx].T*len(x))]:
        with (d/(name+'.txt')).open('x') as f:np.savetxt(f,data,fmt='%.17g')
    with (d/'sets.txt').open('x') as f:
        for name,s in g.items():print(name,*('r'+str(i+1) for i in np.flatnonzero(np.isin(ids,list(s)))),file=f)
def calc(v,k):
    a,b,l,m,r,s=v
    Q=h.analysis([a,l,b,m],k)
    Z=h.analysis([a,r,b,s],k)
    moved=lambda u,t:(h.top(u,k)[0]&~h.top(t,k)[0]).sum(axis=0)/k
    return pd.concat([Q.add_suffix('2'),Z.add_suffix('3'),pd.DataFrame(dict(T=Z.J-Q.J,change_G0=Z.G0-Q.G0,change_G1=Z.G1-Q.G1,change_H=Z.joint-Q.joint,turnover_A=moved(l,r),turnover_B=moved(m,s)))],axis=1)
def run(c):
    x,a,y,b,u,t,w,r,s,g=j.get(c)
    n=x.shape[1]
    z={}
    for f,ids,o in [(x,a,'a'),(y,b,'b')]:
        for key,rows in [('',None),('2',u),('3',t),('w',w)]:
            m=np.ones(len(f),bool) if rows is None else np.isin(ids,rows)
            vv=h.scores(f,ids,g,m)
            assert np.isfinite(vv).all()
            z[o+key]=vv
            if key!='w':rdata(j.P/'input'/('R_'+c)/(o+key),f[m],ids[m],g,vv[0])
            assert np.array_equal(vv[3],z[o][3])
    if c=='R':assert np.array_equal(z['a'],z['a2']) and np.array_equal(z['b'],z['b2'])
    tab=[]
    for meth,idx,k,third,step in [('main',0,.2,'3',1),('wide',0,.2,'w',1),('top10',0,.1,'3',1),('top50',0,.5,'3',1),('midrank',1,.2,'3',1),('unweighted',2,.2,'3',1),('reverse',0,.2,'3',-1),('mean',3,.2,'3',1)]:
        v=[z[q][idx,::step] for q in ['a','b','a2','b2','a'+third,'b'+third]]
        N=int(np.ceil(k*n))
        d=calc(v,N)
        if meth=='main':
            j.out(d.assign(signature=list(g)),j.P/c/'signatures.tsv')
            print(c,d[['J2','J3','T','G02','G03','G12','G13','joint2','joint3','turnover_A','turnover_B']].mean().round(5))
        tab.append(dict(study=c,method=meth,k=N,**d.mean().to_dict()))
    j.out(pd.DataFrame(tab),j.P/c/'sensitivity.tsv')
    with (j.P/c/'scores.npz').open('xb') as fp:np.savez(fp,**z)
