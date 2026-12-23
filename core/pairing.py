"""按锁定规则构建配对分析，原始病例标签不写入交付物。"""
import importlib,sys,csv,gzip,re,numpy as np,pandas as pd
from scipy.stats import rankdata
import settings as L
import stats as h
import sources as j
P=L.P
I=L.I
D=I/'cptac'
out=j.out
seed=dict(P=192601,K=192602,R=192603)
def guard():assert L.ready
def inventory(s,p):
    with gzip.open(I/(s+'.gz'),'rt',encoding='latin1') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):break
        assert next(f).startswith('"ID_REF"')
        probes=[z.split('\t')[0].strip('"') for z in f if not z.startswith('!') and z.strip()]
    with (I/(p+'.tsv')).open(encoding='latin1') as f:
        col=next(f).split('\t').index('ENTREZ_GENE_ID')
        a={}
        for line in f:
            z=line.rstrip('\r\n').split('\t')
            assert z[0] not in a
            a[z[0]]=z[col] if len(z)>col else ''
    assert len(set(probes))==len(probes) and set(probes)<=set(a)
    v=[int(a[t]) for t in probes if re.fullmatch('[1-9][0-9]*',a[t])]
    print(s,len(probes),len(v),len(set(v)))
    return set(v)
def geo(s):
    with gzip.open(I/(s+'.gz'),'rt',encoding='utf8') as f:
        m={t[0]:t[1:] for t in csv.reader(f,delimiter='\t') if t and t[0] in ['!Sample_geo_accession','!Sample_title','!Sample_source_name_ch1']}
    z=pd.read_csv(next(I.glob(s+'_norm*gz')),sep='\t',index_col=0,float_precision='round_trip')
    def label(t):return [re.search(r'US-[0-9]+',x)[0] for x in m[t]]
    a=label('!Sample_title')
    assert label('!Sample_source_name_ch1')==a and set(m['!Sample_geo_accession'])==set(z.columns) and len(a)==len(set(a))==len(z.columns)
    z.columns=[dict(zip(m['!Sample_geo_accession'],a))[t] for t in z.columns]
    assert z.index.is_unique and np.min(z.values)>=0 and np.max(abs(z.sum()-1e6))<1000
    return z,z.index.to_numpy(dtype=int)
def cpt(c):
    code,d={'P':('PDA','pdac'),'K':('CCRCC','ccrcc')}[c]
    m=j.mapping()
    def load(k,t):
        z=j.tab(next(D.glob(k+'-'+d+'*gz')))
        if k=='washu':z=z.set_index('gene_id').drop(columns='gene_name')
        assert z.index.is_unique and all(x.startswith('ENSG') for x in z.index)
        ids=np.array([m.get(v.split('.')[0],0) for v in z.index])
        ids[pd.Index(ids).duplicated(False)]=0
        z=z.loc[:,z.columns.str.endswith(t)]
        z.columns=z.columns.str[:-2]
        assert z.columns.is_unique and len(z.columns)>=40
        return z,ids
    x,a=load('bcm','_T')
    y,b=load('washu','-T')
    mm=pd.read_csv(next(D.glob('mssm*gz')),sep='\t',usecols=['case_id','tumor_code'])
    ok=mm.loc[mm.tumor_code==code,'case_id']
    assert ok.is_unique and (set(x.columns)&set(y.columns))<=set(ok)
    return x,a,y,b
def inputs(c):
    if c=='R':x,a,y,b=(*geo('GSE86562'),*geo('GSE86564'))
    else:x,a,y,b=cpt(c)
    v=sorted(set(x.columns)&set(y.columns))
    print(c,x.shape,y.shape,len(v))
    z=[dict(study=c,patients=len(v),A_tumour=x.shape[1],B_tumour=y.shape[1])]
    ids=[]
    for name,t,u in [('A',x,a),('B',y,b)]:
        xx=t[v].to_numpy(dtype=float)
        ii=np.isfinite(xx).all(axis=1)
        print(name,'nonfinite',sum(~ii),'mapped',sum(u[ii]>0))
        z[0][name+'_removed']=int(sum(~ii))
        z[0][name+'_native']=int(sum(ii))
        assert len(set(u[ii])-{0})==sum(u[ii]>0)
        ids.append((xx[ii],u[ii]))
    (x,a),(y,b)=ids
    u2=(set(a)&set(b))-{0}
    t=inventory('GSE2034','GPL96')
    w=inventory('GSE64555','GPL570')
    u3=u2&t
    uw=u2&w
    g,cv=j.groups(u3&uw)
    uni=set.union(*g.values())
    print('sizes',len(u2),len(u3),len(uw),len(g),len(uni))
    assert len(v)>=40 and min(len(u2),len(u3),len(uw))>=5000 and len(g)>=35
    u=np.array(sorted(u2))
    def align(x,k):
        ix=pd.Index(k[k>0]).get_indexer(u)
        assert np.all(ix>=0)
        xx=x[k>0][ix]
        q=rankdata(xx,axis=0)/len(xx)
        d=q-q.mean(axis=1,keepdims=True)
        return d/np.linalg.norm(d,axis=0),q.mean(axis=1),(xx!=0).mean(axis=1)
    aa,r1,s1=align(x,a)
    bb,r2,s2=align(y,b)
    sim=aa.T@bb
    assert np.isfinite(sim).all()
    aok=(sim.argmax(1)==np.arange(len(v))).sum()
    bok=(sim.argmax(0)==np.arange(len(v))).sum()
    z[0].update(A_to_B=aok,B_to_A=bok,median_pair=np.median(sim.diagonal()),u2=len(u),u3=len(u3),wide=len(uw),signatures=len(g),protected=len(uni),qc=min(aok,bok)>=len(v)*.8)
    return (x,a,y,b,u,np.array(sorted(u3)),np.array(sorted(uw)),(r1+r2)/2,(s1+s2)/2),pd.DataFrame(z),cv
def get(c):
    v=np.load(P/c/'data.npz')
    x,a,y,b,u,t,w,r,s=[v[k] for k in 'xaybutwrs']
    g,_=j.groups(set(t)&set(w))
    return x,a,y,b,u,t,w,r,s,g
def initialize(c):
    guard()
    data,q,cv=inputs(c)
    print(q.to_string(index=False))
    d=P/c
    d.mkdir(exist_ok=False)
    with (d/'data.npz').open('xb') as fp:np.savez(fp,**dict(zip('xaybutwrs',data)))
    out(q,d/'quality.tsv')
    out(cv,d/'coverage.tsv')
