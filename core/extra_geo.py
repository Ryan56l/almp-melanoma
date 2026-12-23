"""仅采用 GSE65904 行名，重建独立于病例表达的 GPL10558 清单，再与 GPL570 等量比较。"""
import importlib,numpy as np,pandas as pd,re,gzip,sys
import controls as m
j=m.j
import scoring as q
h=j.h
def labels():
    f=j.I/'GPL10558.annot.gz'
    g=j.L.geo
    assert j.L.digest(f)=='c914fdbe1130906ce3b9c97f5a75280591c89c617c168fb687c641f683e76b45'
    assert j.L.digest(g)=='b89603e7279dd6cf9e979d8b71c5a7c4e3671f5cd74951ef530a33fb32fc7d46'
    with gzip.open(g,'rt',encoding='latin1') as fp:
        for line in fp:
            if line.startswith('!series_matrix_table_begin'):break
        assert 'ID_REF' in next(fp)
        ids=[t.split('\t',1)[0].strip('"') for t in fp if not t.startswith('!') and t.strip()]
    with gzip.open(f,'rt',encoding='latin1') as fp:
        for line in fp:
            if line.startswith('ID\t'):break
        idx=line.split('\t').index('Gene ID')
        pairs={}
        for line in fp:
            if line.startswith('!'):break
            a=line.split('\t')
            if len(a)>idx:
                assert a[0] not in pairs
                pairs[a[0]]=a[idx]
    assert len(set(ids))==len(ids) and set(ids)<=set(pairs)
    genes=set(int(pairs[p]) for p in ids if re.fullmatch('[1-9][0-9]*',pairs[p]))
    print('芯片探针与唯一编号',len(ids),len(genes))
    return genes
def run(c):
    inv=labels()
    x,a,y,b,u,t,w,r,s,_=j.get(c)
    il=np.intersect1d(u,list(inv))
    g,cv=j.j.groups(set(t)&set(w)&set(il))
    print(c,'基因数',len(il),len(w),len(g))
    assert len(g)>=35
    k=int(np.ceil(x.shape[1]*.2))
    islong=len(il)>len(w)
    big,short=(il,w) if islong else (w,il)
    mm=np.repeat(np.isin(u,big)[None,:],200,axis=0)
    mm[0]=np.isin(u,short)
    keep=mm[0]&mm[1]
    choices=np.flatnonzero(mm[1]&~keep)
    rng=np.random.default_rng(197001+'PKR'.index(c))
    for row in mm[1:]:row[rng.choice(choices,len(big)-len(short),replace=False)]=False
    assert (mm.sum(axis=1)==len(short)).all() and mm[:,keep].all()
    def calc(z,o):
        v=[h.scores(z,o,g,np.ones(len(z),bool) if gene is None else np.isin(o,gene))[0] for gene in [None,u,t,w,il]]
        b,err=m.fast(z,o,g,u,mm)
        assert np.allclose(b[0],v[3 if islong else 4])
        return v,b
    A,l=calc(x,a)
    B,r=calc(y,b)
    table=[]
    for i,lab in enumerate(['GPL96','GPL570','GPL10558'],start=2):
        d=q.calc([A[0],B[0],A[1],B[1],A[i],B[i]],k)
        table.append(dict(study=c,study_genes=len(inv),platform=lab,U3=[len(t),len(w),len(il)][i-2],sets=len(g),members=len(set.union(*g.values())),**{key:d[key].mean()*100 for key in ['J2','J3','T','change_H','turnover_A','turnover_B']}))
    def sel(v):return np.stack([h.top(z,k)[0] for z in v]).astype(int)
    def dist(l,r):return np.abs(l-r).sum(axis=(1,2))*100/(2*k*len(g))
    l,r=sel(l),sel(r)
    inter=((l-h.top(A[0],k)[0])*(r-h.top(B[0],k)[0])).sum(axis=(1,2))*100/(k*len(g))
    # 方向固定为 GPL570 减 GPL10558，较长者截短后再算差。
    sign=-1 if islong else 1
    v=pd.DataFrame(dict(turn_A=dist(l[1:],l[0]),turn_B=dist(r[1:],r[0]),gain=sign*(dist(l,r)[0]-dist(l,r)[1:]),delta_J=sign*(inter[1:]-inter[0])))
    rows=[]
    for name,z in v.items():rows.append(dict(study=c,metric=name,background=len(short),shortened_platform='GPL10558' if islong else 'GPL570',overlap=int(keep.sum()),exchange=len(short)-int(keep.sum()),shortened=len(big)-len(short),sets=len(g),n_draws=len(z),estimate=z.mean(),lo=z.quantile(.025),hi=z.quantile(.975),mcse=z.std()/np.sqrt(len(z))))
    print(c,table[2],v.mean().round(4).to_dict())
    j.out(v,j.P/c/'geo_draws_pp.tsv')
    j.out(pd.DataFrame(rows),j.P/c/'geo_equal_pp.tsv')
    j.out(pd.DataFrame(table),j.P/c/'geo_raw_pp.tsv')
    j.out(cv,j.P/c/'geo_coverage.tsv')
