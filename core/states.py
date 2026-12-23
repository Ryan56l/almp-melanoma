"""按 01_plan.md 复算三个状态，原始数据和个体分值仅留本地。"""
from pathlib import Path
import sys,importlib,hashlib,json
import numpy as np
import pandas as pd
import settings
import pairing as j
F=settings.P
P=F.parent

def build(c):
    x,a,y,b,u,t,w,r,s,g3=j.get(c)
    g2,_=j.j.groups(set(u))
    assert set(t)<=set(w) and list(g2)==list(g3) and len(g2)==50
    assert all((set(g2[k])&set(t))==set(g3[k]) for k in g2)
    z=np.load(F/c/'scores.npz')
    v={}
    for state,U,G in [('A',u,g2),('B',u,g3),('C',t,g3)]:
        for ix,(f,ids) in enumerate([(x,a),(y,b)]):
            m=np.isin(ids,U)
            ss=j.h.scores(f,ids,G,m)[0]
            assert np.isfinite(ss).all()
            if state!='A':
                assert np.array_equal(ss,z['ab'[ix]+('2' if state=='B' else '3')][0])
            v[state+str(ix+1)]=ss
    meta=pd.DataFrame(dict(project=c,signature=list(g2),M2=list(map(len,g2.values())),M3=list(map(len,g3.values()))))
    dd=meta.M2-meta.M3
    assert (dd>0).sum()==48
    for k in ['1','2']:assert np.array_equal(v['A'+k][:,dd==0],v['B'+k][:,dd==0])
    with (P/'private'/(c+'.npz')).open('xb') as fp:np.savez(fp,**v)
    meta.to_csv(P/'private'/(c+'.tsv'),index=False,sep='\t',mode='x')
    print(c,x.shape[1],dd.median(), 'B and C exact')
