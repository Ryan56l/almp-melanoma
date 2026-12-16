"""从 v17 冻结输入重算 TCGA 来源及两套 GEO 尺度敏感性，输出仅含汇总统计。"""
from pathlib import Path as P
import sys, gzip, io, csv, hashlib, sqlite3, argparse, gc, platform
from collections import defaultdict, Counter
import numpy as np
import pandas as pd
if not __debug__: raise RuntimeError("Use Python without -O")
ap=argparse.ArgumentParser()
ap.add_argument('source',type=P,help='v17 reproduction root with inputs/, expected/ and manifest.tsv')
ap.add_argument('dest',type=P,help='new directory')
ap.add_argument('--db',type=P,default=P('C:/Rlibs/org.Hs.eg.db/extdata/org.Hs.eg.sqlite'))
args=ap.parse_args()
S=args.source; I=S/'inputs'; E=S/'expected'; O=args.dest
O.mkdir(parents=True,exist_ok=False)
def read(f,**kw): return pd.read_csv(I/f,sep='\t',**kw)
def rd(n): return pd.read_csv(E/(n+'.tsv'),sep='\t',float_precision='round_trip',dtype={'patient':str,'type':str})
def save(x,n):pd.DataFrame(x).to_csv(O/(n+'.tsv'),index=False,sep='\t',mode='x',float_format='%.12g',na_rep='NA')
def sha(f):
 with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
qc=[]
def check(label,a,b,limit=1e-9):
 err=np.max(np.abs(np.array(a)-np.array(b)))
 print(label,err,flush=True)
 assert np.isfinite(err) and err<=limit,label
 qc.append(dict(check=label,n=np.size(a),max_abs_error=err,tolerance=limit))
manifest=pd.read_csv(S/'manifest.tsv',sep='\t')
assert sha(S/'manifest.tsv')=='06ff3099a41b047946e35aa4b79863ae103b1ab757f808e1a75dea32333e4fe0'
for f,h in manifest.itertuples(index=False,name=None):
 if f.startswith('inputs/'):assert sha(S/f)==h,f
assert sum(manifest.file.str.startswith('inputs/'))==14
links=[]
for f in ['main_scores','tables/S1','tables/S2','tables/S3','tables/S9','tables/S10']+[t+'_'+k for t in ['GSE65904','GSE46517'] for k in ['universe','scores']]:
 links.append((f,sha(E/(f+'.tsv'))))
save(dict(file=[f for f,h in links],sha256=[h for f,h in links]),'baseline_hashes')
print('14 inputs verified',flush=True)
B=5000
rng=np.random.default_rng(20261213)
# 与 v17 相同的患者簇抽样和并列中秩处理
def weights(x):
 g=pd.factorize(x.patient)[0];k=g.max()+1
 return rng.multinomial(k,np.ones(k)/k,size=B)[:,g].astype(float)
# 用抽样频数表示重复标本，按每次抽样后的并列组重新求中秩
def unit(x,w):
 v=np.unique(x,return_inverse=True)[1]
 if len(np.unique(v))==len(v):h=w[:,np.argsort(v)]
 else:
  h=np.zeros((len(w),v.max()+1))
  for j,a in enumerate(v):h[:,a]+=w[:,j]
 r=((h.cumsum(1)-h/2)[:,v]-w.sum(1)[:,None]/2)*np.sqrt(w)
 return r/np.sqrt((r*r).sum(1))[:,None]
def dot(a,b):return (a*b).sum(1)
def add(w):return np.vstack([np.ones(w.shape[1]),w])

# 逐列运算以限制大矩阵峰值内存，保留 v17 的秩截断及原顺序破并列
def score(X,idx,core,full,markers,base):
 idx=pd.Index(idx)
 assert idx.is_unique and X.shape==(len(idx),len(base)) and np.isfinite(X).all()
 c,f,k=[np.flatnonzero(idx.isin(i)) for i in (core,full,markers)]
 assert (len(c),len(f),len(k))==(len(core),len(full),8)
 assert set(c)<=set(f) and not set(k)&set(f)
 d=base[['sample','patient']].copy().reset_index(drop=True)
 d['fib']=X[k].mean(0)
 for label,i in [('core',c),('full',f)]:
  a=X[i]; z=a[np.ptp(a,axis=1)>0]
  if len(z)!=len(i):assert label=='full' and len(z)==304 and set(idx[i[np.ptp(a,axis=1)==0]])=={27141}
  d[label+'_log']=a.mean(0)
  d[label+'_z']=((z-z.mean(1,keepdims=True))/z.std(1,keepdims=True,ddof=1)).mean(0)
 ss=np.empty((2,len(d)));n=len(idx)
 for start in range(0,len(d),40):
  sl=slice(start,start+40)
  r=pd.DataFrame(X[:,sl]).rank().to_numpy().astype('int32')
  w=n+1-pd.DataFrame(r).rank(ascending=False,method='first').values
  for j,i in enumerate([c,f]):
   a=w[i];p=r[i]**.25
   ss[j,sl]=(a*p).sum(0)/p.sum(0)-(n*(n+1)/2-a.sum(0))/(n-len(i))
 d['core'],d['full']=ss
 return d
methods=['ssGSEA','mean','z']
def calc(d,w):
 w=add(w);v=unit(d.fib,w)
 res={}
 for m,j in zip(methods,['','_log','_z']):
  c=dot(unit(d['core'+j],w),v);f=dot(unit(d['full'+j],w),v)
  res[m]=(c,f,c-f)
 return res
def intervals(a):
 assert np.isfinite(a).all() and len(a)==B+1
 return [a[0],*np.quantile(a[1:],[.025,.975])]
def record(row,metric,x):
 row.update(zip([metric,metric+'_low',metric+'_high'],intervals(x)))
def measures(res):
 a,b,c=[res[m][2] for m in methods]
 return dict(ssGSEA=a,mean=b,z=c,ss_minus_mean=a-b,ss_minus_z=a-c)
def tab(rows,label,res,ref,n,patients,bg,ncore,nfull,zsize=None):
 for m,diff in measures(res).items():
  row=dict(design=label,method=m,n=n,patients=patients,background=bg,core_size=ncore,parent_size=nfull,z_parent_size=zsize or nfull,B=B)
  if m in methods:
   record(row,'core',res[m][0]);record(row,'parent',res[m][1])
  record(row,'estimate',diff)
  record(row,'change',diff-measures(ref)[m])
  rows.append(row)
def validate(name,current,arch):
 assert current['sample'].tolist()==arch['sample'].tolist() and current.patient.tolist()==arch.patient.tolist()
 fields=['fib','core','full','core_log','full_log','core_z','full_z']
 check(name+'_rank',current[fields].rank(),arch[fields].rank(),0)
 check(name+'_means',current[['fib']+fields[3:]],arch[['fib']+fields[3:]],1e-10)
 check(name+'_ss',current[['core','full']],arch[['core','full']],1e-6)
def compare(label,res,table,group,first=False):
 a=rd('tables/S'+str(table))
 for m,k in zip(methods[:1] if first else methods,['ssGSEA','log mean','z mean']):
  o=a[(a.group==group)&(a.method==k)&a.metric.isin(['core','full','delta'])].set_index('metric').loc[['core','full','delta'],['estimate','low','high']]
  check(label+'_'+m,[intervals(t) for t in res[m]],o,1e-10)
# 冻结的成员和参照从原始清单核对
cv=rd('tables/S1'); key=rd('tables/S2')
gmt=[s.split('\t')[2:] for s in (I/'ALMP_gene_set_v1.gmt').read_text(encoding='utf-8-sig').splitlines()]
mp=read('map_symbol2entrez_all.tsv').set_index('gene_symbol').entrez
markers=read('MCPcounter_genes.txt')
markers=markers[markers['Cell population']=='Fibroblasts'].copy()
markers.columns=['symbol','population','entrez','ensembl']
assert markers.reset_index(drop=True).equals(key.iloc[:,:4])
mk=markers.entrez.tolist()
assert cv[cv.segment!='marker'].symbol.tolist()==gmt[5]
assert set(cv[cv.segment.str.contains('core')].symbol)==set(gmt[0])
assert set(cv[cv.segment=='marker'].id)==set(mk)
assert np.allclose(cv.id[:308],mp.reindex(gmt[5]),equal_nan=True)
def sets(mask):
 t=cv[mask & (cv.segment!='marker')]
 return t[t.segment.str.contains('core')].id.astype(int).tolist(),t.id.astype(int).tolist()
# 构造两套 TCGA 矩阵
m=read('full_mrna_data.tsv',dtype={'sampleId':'category','patientId':'category','entrezGeneId':'int32'})
assert not m.duplicated(['entrezGeneId','sampleId']).any()
assert all(r.sampleId[:12]==r.patientId for r in m[['sampleId','patientId']].drop_duplicates().itertuples())
gi,genes=pd.factorize(m.entrezGeneId);si,ids=pd.factorize(m.sampleId)
X=np.full((len(genes),len(ids)),np.nan);X[gi,si]=m.value
del m,gi,si
assert np.isfinite(X).all() and X.min()>=0 and X.shape==(20339,472)
X=np.log2(X+1)
assert (cv.id.isin(genes)==cv.tcga).all()
core,full=sets(cv.tcga);assert (len(core),len(full))==(22,305)
base=pd.DataFrame(dict(sample=ids,patient=ids.str[:12],type=ids.str[13:15]))
assert base.patient.nunique()==469
w=weights(base)
# 接续 v17 S3、S4 及 S9、S10 的抽样顺序
weights(base[base.type=='01']);weights(base[base.type=='06'])
weights(pd.DataFrame({'patient':np.arange(458)}))
C=score(X,genes,core,full,mk,base)
path=I/'TCGA-SKCM.star_tpm.tsv.gz'
with gzip.open(path,'rt') as f:cols=next(f).strip().replace('"','').split('\t')[1:]
samples=pd.Series(cols,index=[i[:15] for i in cols])
samples=samples[samples.index.isin(ids)]
assert samples.index.is_unique and len(samples)==472
vials=samples.loc[ids].tolist(); assert vials==rd('main_scores').vial.tolist()
Y=np.empty((60660,len(ids)));ens=[];i=0
for a in pd.read_csv(path,sep='\t',index_col=0,chunksize=3000,float_precision='round_trip'):
 Y[i:i+len(a)]=a[vials].values;ens.extend(a.index);i+=len(a)
assert i==60660 and len(set(ens))==i and Y.min()>=0
del a
tpm=np.array([(np.exp2(col)-1).sum() for col in Y.T])
check('Xena_TPM_total',tpm,1e6,.05)
keys=[g.split('.')[0] for g in ens];freq=Counter(keys)
ix={g:i for i,g in enumerate(keys) if freq[g]==1}
# 匹配双方实测行中双向唯一的标识，排除重复的去版本 Ensembl 键
con=sqlite3.connect(args.db.resolve().as_uri()+'?mode=ro',uri=True)
left=defaultdict(set);right=defaultdict(set);allright=defaultdict(set);cg=set(genes)
for g,e in con.execute('SELECT gene_id,ensembl_id FROM genes JOIN ensembl USING(_id)'):
 g=int(g);allright[e].add(g)
 if g in cg and e in ix:left[g].add(e);right[e].add(g)
con.close()
pairs={g:next(iter(l)) for g,l in left.items() if len(l)==1 and len(right[next(iter(l))])==1}
assert all(pairs[g]==e for g,e in zip(mk,markers.ensembl))
assert set(full+mk)<=set(pairs) and len(pairs)==19395
# Xena 保留完整行和原始次序。给未参与映射的背景行分配不重叠的临时负键
yi=-np.arange(1,len(Y)+1,dtype='int64')
for g,e in pairs.items():yi[ix[e]]=g
F=Y[[ix[pairs[k]] for k in mk]].mean(0)
primary=C.copy();primary['fib']=F
validate('S3',primary,rd('main_scores'))
p=calc(primary,w);compare('S3_replay',p,3,'All')
ct=[];stored={}
def tcase(name,s,bg,fullsize,zsize=None):
 r=calc(s,w);stored[name]=r
 tab(ct,name,r,p,len(s),s.patient.nunique(),bg,22,fullsize,zsize)
 print(name,[round(v[0],6) for v in measures(r).values()],flush=True)
tcase('C_X',primary,len(X),305)
tcase('C_C',C,len(X),305)
A=score(Y,yi,core,full,mk,base)
check('Xena_reference',A.fib,F,1e-11)
tcase('X_X',A,len(Y),305,304)
a0=A.copy();a0['fib']=C.fib
tcase('X_C',a0,len(Y),305,304)
bg=[g for g in genes if g in pairs]
xc=X[genes.get_indexer(bg)];yc=Y[[ix[pairs[g]] for g in bg]]
keep=(np.ptp(xc,axis=1)>0)&(np.ptp(yc,axis=1)>0)
mapping=pd.DataFrame(dict(entrez=bg,ensembl=[pairs[g] for g in bg],c_variable=np.ptp(xc,axis=1)>0,x_variable=np.ptp(yc,axis=1)>0,shared_variable=keep,global_unique=[len(allright[pairs[g]])==1 for g in bg]))
save(mapping,'background_map')
assert set(full)-set(mapping[keep].entrez)=={27141}
for nm,mask in [('shared',keep),('strict',keep & mapping.global_unique.values)]:
 h=mapping[mask].entrez.tolist()
 f=[g for g in full if g in h]
 assert set(core+mk)<=set(h)
 for lab,x in [('C_C',xc),('X_X',yc)]:
  tcase(nm+'_'+lab,score(x[mask],h,core,f,mk,base),len(h),len(f))

# 配对分解，分开改变 CIDEB、背景及背景内的行顺序
contr=[]
def paired(n,a,b):
 for m in measures(a):
  row=dict(comparison=n,method=m,B=B)
  record(row,'paired_change',measures(a)[m]-measures(b)[m]);contr.append(row)
def focused(label,matrix,keys):
 s=score(matrix,keys,core,f304,mk,base)
 z=calc(s,w);tab(ct,label,z,p,len(s),s.patient.nunique(),len(keys),22,304)
 return z
f304=[g for g in full if g!=27141]
xn=focused('X_304',Y,yi)
cn=focused('C_304',X,genes)
hh=mapping[keep].entrez.to_numpy()
sel=np.isin(yi,hh)
xs=focused('shared_X_native_order',Y[sel],yi[sel])
paired('X_304 minus X_X',xn,stored['X_X'])
paired('C_304 minus C_C',cn,stored['C_C'])
paired('shared_X_native_order minus X_304',xs,xn)
paired('shared_X_X minus shared_X_native_order',stored['shared_X_X'],xs)
paired('shared_C_C minus C_304',stored['shared_C_C'],cn)
paired('shared_X_X minus shared_C_C',stored['shared_X_X'],stored['shared_C_C'])
paired('X_X minus C_C',stored['X_X'],stored['C_C'])
save(contr,'S19_decomposition')

save(ct,'S15_TCGA')
refcor=pd.DataFrame({'variable':markers.symbol.tolist()+['eight_marker_mean'],'spearman':[pd.Series(X[genes.get_loc(k)]).rank().corr(pd.Series(Y[ix[pairs[k]]]).rank()) for k in mk]+[C.fib.rank().corr(A.fib.rank())]})
save(refcor,'marker_concordance')
del Y,xc,yc,x
gc.collect()

# GEO 的尺度在探针选择和基因聚合后切换，参照与评分同步切换
def geo(file):
 h,b=gzip.decompress((I/file).read_bytes()).decode().split('!series_matrix_table_begin')
 a=[row[1:]for row in csv.reader(h.splitlines(),delimiter='\t') if row and row[0]=='!Sample_characteristics_ch1']
 return pd.read_csv(io.StringIO(b.split('!series_matrix_table_end')[0]),sep='\t',index_col=0),a
def eligible(p):
 p=p.dropna(subset=['symbol','entrez'])
 p=p[p.entrez.str.isnumeric()&(p.symbol!='---')&~p.symbol.str.contains('///',regex=False)].copy()
 p.entrez=p.entrez.astype(int);assert p.index.is_unique
 return p

scale=[];gout=[];dout=[];grank=[]
def describe(tag,part,m,method):
 v=np.asarray(m,dtype=float)
 a=dict(cohort=tag,subset=part,rows=v.shape[0],samples=v.shape[1],processing=method,missing=int((~np.isfinite(v)).sum()),zero=int((v==0).sum()),negative=int((v<0).sum()))
 assert a['missing']==a['zero']==a['negative']==0
 for nm,j in [('x',v),('log2x',np.log2(v)),('log2p1',np.log2(v+1))]:
  a.update(zip([nm+'_'+k for k in ('min','p01','p25','median','p75','p99','max')],np.quantile(j,[0,.01,.25,.5,.75,.99,1])))
 a.update(sample_median_min=np.median(v,axis=0).min(),sample_median_max=np.median(v,axis=0).max())
 scale.append(a)
def analyze(tag,file):
 old=tag=='GSE46517'
 v,a=geo(file)
 with gzip.open(I/file,'rt',encoding='utf8') as f:
  info=next(l for l in f if l.startswith('!Sample_data_processing')).strip().split('\t')[1:]
 assert len(info)==v.shape[1] and len(set(info))==1
 assert ('RMAExpress' if old else 'cubic spline') in info[0]
 proc='RMAExpress' if old else 'cubic spline'
 describe(tag,'deposited',v,proc)
 if old:
  assert v.loc['1007_s_at','GSM1131566']==190.8515442
  meta=pd.DataFrame(dict(sample=v.columns,patient=[s.split(': ')[-1] if s.startswith('patient id: ') else '' for s in a[1]],tissue=a[0]))
  meta=meta[meta.tissue.eq('tissue type: Metastatic Melanoma')&meta.patient.ne('')]
  assert len(meta)==52 and meta.patient.nunique()==40
  text=(I/'GPL96_platform.txt').read_text(encoding='utf8',errors='replace').split('!platform_table_begin')[1].split('!platform_table_end')[0]
  plat=pd.read_csv(io.StringIO(text),sep='\t',quoting=3,usecols=['ID','Gene Symbol','ENTREZ_GENE_ID'],dtype=str).set_index('ID')
  plat=eligible(plat.rename(columns={'Gene Symbol':'symbol','ENTREZ_GENE_ID':'entrez'}))
 else:
  assert v.loc['ILMN_1343291','GSM1608738']==20762.59
  s=read('sdrf.tsv').set_index('Assay Name').loc[v.columns]
  assert len(s)==214 and s.index.is_unique
  meta=pd.DataFrame(dict(sample=v.columns,patient=s['Comment [Sample_title]'].str.extract(r'patient (\d+)$')[0].values,tissue=s['Characteristics [organism part]'].values,stage=s['Characteristics [tumor stage]'].values))
  assert meta.patient.is_unique and meta.patient.notna().all()
  meta=meta[meta.stage.isin(['Regional','General','In-transit'])]
  assert len(meta)==177
  plat=eligible(read('platform.tsv',dtype=str,index_col=0))
  plat=plat[plat.groupby('symbol').entrez.transform('nunique')==1]
 sm=meta['sample'].tolist()
 describe(tag,'eligible_probes',v[sm],proc)
 j=v[sm].join(plat,how='inner')
 j=j[np.isfinite(j[sm]).all(axis=1)].copy()
 if old:
  j['avg']=j[sm].mean(axis=1)
  j=j.sort_values('avg',ascending=False,kind='stable').drop_duplicates('entrez')
  Y=j.set_index('entrez')[sm];Y=Y.loc[sorted(Y.index,key=str)]
  plat=plat[plat.groupby('symbol').entrez.transform('nunique')==1]
  pairs=set(zip(plat.symbol,plat.entrez));sub=base.type.ne('01')
 else:
  j=j[j[sm].max(axis=1)>j[sm].min(axis=1)]
  Y=j.groupby('entrez')[sm].mean()
  pairs=set(zip(j.symbol,j.entrez));sub=base.type.eq('06')
 Z=X[:,sub.to_numpy()]
 y0=np.log2(Y+1)
 if old:y0=y0.round(6)
 G=pd.Index(sorted(y0.index[y0.index.isin(genes[np.ptp(Z,axis=1)>0])&(y0.max(axis=1)>y0.min(axis=1))],key=str))
 assert G.tolist()==rd(tag+'_universe').entrez.tolist()
 used=[pd.notna(n) and n in G and ((s,n) in pairs or (old and n in mk)) for s,n in zip(cv.symbol,cv.id)]
 assert used==cv[tag+'_used'].tolist()
 c,f=sets(cv[tag+'_used'])
 assert (len(G),len(c),len(f))==((12170,17,230) if old else (19776,22,272))
 Y=Y.loc[G].values
 describe(tag,'scoring_background',Y,proc)
 describe(tag,'eight_markers',Y[G.isin(mk)],proc)
 describe(tag,'programme',Y[G.isin(f)],proc)
 arch=rd(tag+'_scores')
 tc=score(Z[genes.get_indexer(G)],G,c,f,mk,base[sub])
 validate(tag+'_TCGA',tc,arch[arch.cohort!=tag].reset_index(drop=True))
 wg,wt=weights(meta),weights(tc)
 t=calc(tc,wt)
 compare(tag+'_TCreplay',t,10 if old else 9,'TCGA 06+07' if old else 'TCGA 06',old)
 if not old:weights(meta[meta.tissue=='Lymph node'])
 scenarios={'v17':y0.loc[G].values}
 if old:scenarios['log2p1_unrounded']=np.log2(Y+1)
 scenarios.update(log2x=np.log2(Y),deposited=Y)
 for label,V in scenarios.items():
  d=score(V,G,c,f,mk,meta)
  r=calc(d,wg)
  if label=='v17':
   ar=arch[arch.cohort==tag].reset_index(drop=True)
   validate(tag,d,ar);compare(tag,r,10 if old else 9,tag,old)
   ref=r;d0=d
  tab(gout,tag+'_'+label,r,ref,len(d),d.patient.nunique(),len(G),len(c),len(f))
  for k in ['core','full','fib']:
   grank.append(dict(cohort=tag,scenario=label,measure=k,rank_changes=int((d[k].rank()!=d0[k].rank()).sum()),concordance=d[k].rank().corr(d0[k].rank())))
  for name,u in measures(r).items():
   D=measures(t)[name]-u
   row=dict(cohort=tag,scale=label,method=name,TCGA=measures(t)[name][0],GEO=u[0],D=D[0],D_change=measures(ref)[name][0]-u[0])
   if not old:
    record(row,'D',D)
    record(row,'D_change',measures(ref)[name]-u)
   dout.append(row)
  print(tag,label,[round(float(v[2][0]),6) for v in r.values()],flush=True)
analyze('GSE65904','geo.gz')
analyze('GSE46517','GSE46517_series_matrix.txt.gz')
save(scale,'S16_scale')
save(gout,'S17_GEO')
save(dout,'S18_D')
save(grank,'rank_checks')
save(qc,'replay_checks')
(O/'environment.txt').write_text('\n'.join(['Python '+platform.python_version(),'numpy '+np.__version__,'pandas '+pd.__version__,'org.Hs.eg.db SQLite SHA256 '+sha(args.db),'NumPy PCG64 seed 20261213, B=5000']),encoding='utf8')
print('OK')

