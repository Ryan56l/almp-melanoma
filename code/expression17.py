from pathlib import Path as P
import gzip,io,csv,sys,hashlib,os
import numpy as np,pandas as pd
I=P('inputs')
O=P(sys.argv[1])
O.mkdir(parents=True)
T=O/'tables';T.mkdir()
def out(x,name,tab=False):
 x.to_csv((T if tab else O)/(name+'.tsv'),sep='\t',index=False,mode='x',na_rep='NA',float_format='%.17g')
def read(f,**kw):return pd.read_csv(I/f,sep='\t',**kw)
def gmt(f):return [s.split('\t')[2:] for s in (I/f).read_text(encoding='utf-8-sig').splitlines()]
gm=gmt('ALMP_gene_set_v1.gmt')
mp=read('map_symbol2entrez_all.tsv').set_index('gene_symbol').entrez
assert mp.index.is_unique and set(gm[5])==set(sum(gm[:3],[]))
def mem(i):return mp.reindex(gm[i]).dropna().astype(int)
markers=read('MCPcounter_genes.txt')
markers=markers[markers['Cell population']=='Fibroblasts'].copy()
markers.columns=['symbol','population','entrez','ensembl']
mk=markers.entrez.to_numpy()
assert len(set(mk))==8 and not set(mk)&set(mem(5))
# 从长表按键而非位置构建矩阵
m=read('full_mrna_data.tsv',dtype={'sampleId':'category','patientId':'category','entrezGeneId':'int32'})
assert not m.duplicated(['entrezGeneId','sampleId']).any()
assert all(r.sampleId[:12]==r.patientId for r in m[['sampleId','patientId']].drop_duplicates().itertuples())
gi,genes=pd.factorize(m.entrezGeneId);si,ids=pd.factorize(m.sampleId)
X=np.full((len(genes),len(ids)),np.nan);X[gi,si]=m.value
del m,gi,si
assert np.isfinite(X).all() and X.min()>=0 and X.shape==(20339,472)
X=np.log2(X+1)
# 固定官方八行，拒绝任何缺失和一对多
xp=I/'TCGA-SKCM.star_tpm.tsv.gz'
with gzip.open(xp,'rt') as f:
 head=next(f);wanted=set(markers.ensembl)
 lines=[s for s in f if s.split('\t',1)[0].strip('"').split('.')[0] in wanted]
v=pd.read_csv(io.StringIO(head+''.join(lines)),sep='\t',index_col=0,float_precision='round_trip')
v.index=v.index.str.split('.',regex=False).str[0]
def extract(x,a):
 assert x.index.is_unique and set(x.index)==set(a.ensembl)==wanted and len(x)==8
 samples=pd.Series(x.columns,index=x.columns.str[:15]);samples=samples[samples.index.isin(ids)]
 assert samples.index.is_unique and set(samples.index)==set(ids)
 y=x.loc[a.ensembl,samples.loc[ids]].T
 assert np.isfinite(y.values).all() and y.min().min()>=0
 y.columns=a.symbol.values
 return y.sort_index(axis=1)
y=extract(v,markers)
assert y.equals(extract(v.sample(frac=1,random_state=1601).iloc[:,::-1],markers.sample(frac=1,random_state=1602)))
d=pd.DataFrame(dict(sample=ids,patient=ids.str[:12],vial=y.index,type=ids.str[13:15],fib=y.mean(axis=1).values))
assert d.patient.nunique()==469
out(y.reset_index(names='vial'),'marker_values')
markers['matched']=markers.ensembl.isin(v.index)
out(markers,'S2',True)
print('MCP',y.shape,'row order test passed',flush=True)
def rho(x,y):
 a=pd.Series(x).rank().to_numpy();b=pd.Series(y).rank().to_numpy()
 return np.corrcoef(a,b)[0,1]
# ssGSEA 无量纲化前的积分，保留原始基因顺序处理并列
class Matrix:
 def __init__(self,x,idx):
  self.x=x;self.g=pd.Index(idx);self.n=len(idx)
  assert self.g.is_unique and np.isfinite(x).all()
  r=pd.DataFrame(x).rank().to_numpy().astype('int32')
  self.w=self.n+1-pd.DataFrame(r).rank(ascending=False,method='first').values
  self.p=r**.25
 def ix(self,g):return np.flatnonzero(self.g.isin(g))
 def ss(self,i):
  a=self.w[i];b=self.p[i];n=self.n
  return (a*b).sum(0)/b.sum(0)-(n*(n+1)/2-a.sum(0))/(n-len(i))
 def scores(self,base,c,f,cohort):
  r=base.copy();r['cohort']=cohort
  for label,i in [('core',c),('full',f)]:
   a=self.x[i];assert (a.std(1)>0).all()
   r[label]=self.ss(i)
   r[label+'_log']=a.mean(0)
   r[label+'_z']=((a-a.mean(1,keepdims=True))/a.std(1,keepdims=True,ddof=1)).mean(0)
  return r
M=Matrix(X,genes)
c=M.ix(mem(0));u=M.ix(mem(5));extra=np.setdiff1d(u,c)
assert (len(c),len(u),len(extra))==(22,305,283)
d=M.scores(d,c,u,'TCGA')
out(d,'main_scores')
print('main',rho(d.core,d.fib),rho(d.full,d.fib),flush=True)
pos={k:M.ix(list(map(int,a))) for k,a in zip(['EMT','ECM'],gmt('positive_controls_MSigDB_2025.1.Hs.gmt'))}
clean={k+'_clean':np.setdiff1d(i,M.ix(mk)) for k,i in pos.items()}
path=M.ix(mem(1));eff=M.ix(mem(2))
sets={'core':c,'full':u,'noncore':extra,'pathway':path,'effectors':eff,'core_pathway':np.union1d(c,path),'core_effectors':np.union1d(c,eff),**pos,**clean}
for g,n in mem(0).items():sets['omit_'+g]=c[genes[c]!=n]
sets['omit_pair']=c[~genes[c].isin(mp[['RARRES2','SERPINE1']])]
out(pd.DataFrame([(k,n,n in mk) for k,i in sets.items() for n in genes[i]],columns=['set','entrez','marker']),'members')
out(pd.DataFrame({'sample':ids,**{k:M.ss(i)for k,i in sets.items()}}),'modules')
# 匹配时用中秩保留全部相同观测，完全阳性单列，候选成员按 Entrez 排序
def quant(v,k=10):
 return np.ceil((pd.Series(v).rank(method='average').to_numpy()-.5)*k/len(v)).astype(int)
mean=X.mean(1);sd=X.std(1,ddof=1);freq=(X>0).mean(1)
def strat(m,s,f):
 h=quant(m)*100
 fbin=np.full(len(f),11);sel=f<1
 fbin[sel]=quant(f[sel])
 return {'primary':h+fbin,'pooled':h+quant(f),'variance':h+quant(s)}
rules=strat(mean,sd,freq)
per=np.random.default_rng(1751).permutation(len(genes))
for k,a0 in strat(mean[per],sd[per],freq[per]).items():
 assert np.array_equal(a0,rules[k][per])
assert len(set(rules['primary'][freq==1]%100))==1
outside=np.flatnonzero(~genes.isin(mk)&~np.isin(np.arange(len(genes)),u))
out(pd.DataFrame(dict(entrez=genes,mean=mean,sd=sd,positive=freq,**rules)),'strata')
# 固定排名矩阵，抽样向量不依赖原始行顺序
def groups(keys,mask,target,order):
 lookup=order[np.isin(order,mask)]
 lookup=lookup[np.argsort(genes[lookup])]
 return [(k,lookup[keys[lookup]==k],int(sum(keys[target]==k))) for k in sorted(set(keys[target]))]
def sample_sets(parts,pool,need,rng):
 # 各层内均匀无放回；跨次独立重复
 block=[]
 for k,w,n in parts:
  if len(w)==0:continue
  if n>=len(w):block.append(np.tile(w,(5000,1)))
  elif n==1:block.append(rng.choice(w,(5000,1)))
  else:block.append(np.array([rng.choice(w,n,replace=False) for _ in range(5000)]))
 a=np.column_stack(block);miss=need-a.shape[1]
 if miss:
  pool=pool[np.argsort(genes[pool])]
  b=np.array([rng.choice(pool[~np.isin(pool,h)],miss,replace=False) for h in a])
  a=np.column_stack([a,b])
 return a,miss
def refs():
 rows=[];members=[];bal=[];use=[];supply=[]
 z=(X-mean[:,None])/np.maximum(sd[:,None],1e-15)
 fr=pd.Series(d.fib).rank().to_numpy(copy=True);fr-=fr.mean();fr/=np.linalg.norm(fr)
 def cor(x):
  order=np.argsort(x)
  if np.any(np.diff(x[order])==0):return rho(x,d.fib)
  return np.dot(fr[order],lin)/scale
 lin=np.arange(X.shape[1],dtype=float);lin-=lin.mean();scale=np.linalg.norm(lin)
 def metric(ii):
  return [mean[ii].mean(),freq[ii].mean(),sd[ii].mean(),z[ii].mean(0).std(ddof=1)]
 M.p=np.ascontiguousarray(M.p);M.w=np.ascontiguousarray(M.w)
 for ri,(rule,bins) in enumerate(rules.items()):
  for li,(label,pool,target,keep) in enumerate([('outside',outside,c,False),('within',extra,c,False),('expanded',outside,extra,True)]):
   if ri and not keep:continue
   parts=groups(bins,pool,target,np.arange(len(genes)))
   other=groups(bins,pool,target,per)
   for (k,w,n),(h,vv,nn) in zip(parts,other):
    assert k==h and n==nn and np.array_equal(w,vv)
    supply.append((rule,label,k,n,len(w),max(n-len(w),0)))
   seed=17001+ri*10+li
   A,miss=sample_sets(parts,pool,len(target),np.random.default_rng(seed))
   assert not np.isin(A,M.ix(mk)).any() and not (np.diff(np.sort(A,axis=1),axis=1)==0).any()
   if rule=='primary':
    assert np.array_equal(A,sample_sets(other,pool[::-1],len(target),np.random.default_rng(seed))[0])
   count=np.bincount(A.ravel(),minlength=len(genes))
   for i in pool:
    if count[i]:use.append((rule,label,genes[i],count[i]))
   stats=[]
   for j,a in enumerate(A,1):
    ix=np.r_[c,a] if keep else a
    rows.append((rule,label,j,len(ix),miss,cor(M.ss(ix))))
    members.append(' '.join(map(str,genes[a])))
    stats.append(metric(a))
   for name,value,sim in zip(['mean_log','positive_fraction','mean_gene_sd','sd_of_mean_z'],metric(target),np.array(stats).T):
    bal.append((rule,label,name,value,*np.quantile(sim,[.025,.5,.975]),np.sum(count>0),count.max(),sum(count==5000)))
   print(rule,label,miss,flush=True)
 b=pd.DataFrame(rows,columns=['rule','pool','draw','size','fallback','rho'])
 out(b,'reference_draws')
 b['drawn_entrez']=members;out(b[['rule','pool','draw','drawn_entrez']],'reference_sets')
 out(pd.DataFrame(bal,columns=['rule','pool','feature','actual','q025','median','q975','unique_sampled','max_reuse','always_selected']),'S13',True)
 out(pd.DataFrame(use,columns=['rule','pool','entrez','appearances']),'reference_usage')
 out(pd.DataFrame(supply,columns=['rule','pool','stratum','required','available','deficit']),'S14',True)
refs()
# 从探针及原始提交者标签重建两个外部队列
def geo(file):
 h,b=gzip.decompress((I/file).read_bytes()).decode().split('!series_matrix_table_begin')
 a=[row[1:]for row in csv.reader(h.splitlines(),delimiter='\t') if row and row[0]=='!Sample_characteristics_ch1']
 return pd.read_csv(io.StringIO(b.split('!series_matrix_table_end')[0]),sep='\t',index_col=0),a
def eligible(p):
 p=p.dropna(subset=['symbol','entrez'])
 p=p[p.entrez.str.isnumeric()&(p.symbol!='---')&~p.symbol.str.contains('///',regex=False)].copy()
 p.entrez=p.entrez.astype(int);assert p.index.is_unique
 return p
coverage=pd.DataFrame({'symbol':gm[5]+markers.symbol.tolist()})
coverage['id']=coverage.symbol.map(mp).fillna(coverage.symbol.map(markers.set_index('symbol').entrez)).astype('Int64')
coverage['tcga']=coverage.id.isin(genes)
coverage['segment']=['+'.join(s for i,s in enumerate(['core','KEGG','effector'])if g in gm[i])or 'marker' for g in coverage.symbol]
pathways=pd.read_csv(I/'ALMP_pathway_membership_v1.csv')
assert set(pathways.gene_symbol)==set(gm[1])
coverage['KEGG']=coverage.symbol.map(pathways.groupby('gene_symbol').pathway_id.apply(lambda a:'|'.join(sorted(a))))
coverage['source']=np.where(coverage.symbol.isin(gm[5]),'Frozen ALMP v1 GMT','MCP-counter marker list')
roles={}
for label,names in [('adipokine receptor','LEPR ADIPOR1 ADIPOR2'),('adipokine or related secreted factor','LEP ADIPOQ RETN RBP4 ANGPTL4 LCN2 CFD FABP4 ITLN1 RARRES2 SERPINA12 APLN'),('inflammatory or vascular mediator','IL6 TNF VEGFA SERPINE1'),('other adipokine-related factor or precursor','FNDC5 GPNMB NAMPT'),('lipid droplet','PLIN1 PLIN2 PLIN3 PLIN4 PLIN5 CIDEC'),('lipolysis or glycerolipid metabolism','PNPLA2 DGAT1 DGAT2 LPL LIPE MGLL ABHD5'),('fatty acid synthesis or modification','SCD FASN ACLY ACACA ACACB ELOVL2 ELOVL5 ELOVL6 FADS1 FADS2'),('fatty acid transport, activation or oxidation','CPT1A CPT1B ACADM HADHA ACSL1 ACSL3 ACSL4 ACSL5 CD36 SLC27A1 SLC27A4'),('sterol handling','SOAT1 SQLE HMGCR LDLR PCSK9')]:
 for name in names.split():roles[name]=label
assert set(roles)==set(gm[0]+gm[2])
coverage['annotation']=[roles.get(g,'pathway membership' if g in gm[1] else 'fibroblast reference')for g in coverage.symbol]
coverage['NCBI_gene']=coverage.id.apply(lambda n:'' if pd.isna(n) else 'https://www.ncbi.nlm.nih.gov/gene/'+str(int(n)))
def external(Y,pairs,meta,tag,sub):
 Z=X[:,sub];G=Y.index[Y.index.isin(genes[np.ptp(Z,axis=1)>0])&(Y.max(axis=1)>Y.min(axis=1))]
 if tag=='GSE65904':G=pd.Index(sorted(G,key=str))
 coverage[tag+'_background']=coverage.id.isin(G)
 coverage[tag+'_used']=[pd.notna(n) and n in G and ((s,n) in pairs or (tag=='GSE46517' and n in mk)) for s,n in zip(coverage.symbol,coverage.id)]
 ok=coverage[coverage[tag+'_used']]
 i=np.flatnonzero(G.isin(ok.id)&G.isin(mem(0)));j=np.flatnonzero(G.isin(ok.id)&G.isin(mem(5)))
 k=np.flatnonzero(G.isin(mk));assert len(k)==8 and set(markers.symbol)<=set(ok.symbol)
 print(tag,len(G),len(i),len(j),flush=True)
 out(pd.DataFrame({'entrez':G}),tag+'_universe')
 rows=[]
 for x,base,n in [(Y.loc[G].values,meta,tag),(Z[genes.get_indexer(G)],d.loc[sub,['sample','patient']].copy(),'TCGA_'+tag)]:
  base=base.reset_index(drop=True);base['fib']=x[k].mean(0)
  mx=Matrix(x,G)
  a=mx.scores(base,i,j,n)
  jj=mx.ix(mem(5))
  a['full_id']=mx.ss(jj)
  a['core_id']=mx.ss(mx.ix(mem(0)))
  rows.append(a)
  print(n,rho(a.core,a.fib),rho(a.full,a.fib),flush=True)
 out(pd.concat(rows),tag+'_scores')
v,a=geo('geo.gz')
s=read('sdrf.tsv').set_index('Assay Name').loc[v.columns]
assert len(s)==214 and s.index.is_unique
meta=pd.DataFrame(dict(sample=v.columns,patient=s['Comment [Sample_title]'].str.extract(r'patient (\d+)$')[0].values,tissue=s['Characteristics [organism part]'].values,stage=s['Characteristics [tumor stage]'].values))
assert meta.patient.is_unique and meta.patient.notna().all()
meta['eligible']=meta.stage.isin(['Regional','General','In-transit'])
out(meta,'GSE65904_flow')
meta=meta[meta.eligible];assert len(meta)==177
p=eligible(read('platform.tsv',dtype=str,index_col=0));p=p[p.groupby('symbol').entrez.transform('nunique')==1]
j=v[meta['sample']].join(p,how='inner');A=j[meta['sample']]
j=j[np.isfinite(A).all(axis=1)&(A.max(axis=1)>A.min(axis=1))]
Y=np.log2(j.groupby('entrez')[meta['sample'].tolist()].mean()+1)
external(Y,set(zip(j.symbol,j.entrez)),meta,'GSE65904',d.type.eq('06').values)
v,a=geo('GSE46517_series_matrix.txt.gz')
meta=pd.DataFrame(dict(sample=v.columns,patient=[s.split(': ')[-1] if s.startswith('patient id: ') else '' for s in a[1]],tissue=a[0]))
meta['eligible']=meta.tissue.eq('tissue type: Metastatic Melanoma')&meta.patient.ne('')
out(meta,'GSE46517_flow')
meta=meta[meta.eligible];assert len(meta)==52 and meta.patient.nunique()==40
text=(I/'GPL96_platform.txt').read_text(encoding='utf8',errors='replace').split('!platform_table_begin')[1].split('!platform_table_end')[0]
p=pd.read_csv(io.StringIO(text),sep='\t',quoting=3,usecols=['ID','Gene Symbol','ENTREZ_GENE_ID'],dtype=str).set_index('ID')
p=eligible(p.rename(columns={'Gene Symbol':'symbol','ENTREZ_GENE_ID':'entrez'}))
j=v[meta['sample']].join(p,how='inner')
j=j[np.isfinite(j[meta['sample']]).all(axis=1)].copy()
j['avg']=j[meta['sample']].mean(axis=1)
y=j.sort_values('avg',ascending=False,kind='stable').drop_duplicates('entrez')
out(y[['symbol','entrez']].reset_index(names='probe'),'GPL96_selected')
Y=np.log2(y.set_index('entrez')[meta['sample']]+1).round(6);Y=Y.loc[sorted(Y.index,key=str)]
p=p[p.groupby('symbol').entrez.transform('nunique')==1]
external(Y,set(zip(p.symbol,p.entrez)),meta,'GSE46517',d.type.ne('01').values)
out(coverage,'S1',True)
# 从 DNA 样本条码独立匹配到同一管
pur=read('ALMP_ABSOLUTE_GDC_input.tsv')
pur['vial']=pur['sample'].str[:16]
pur=pur[pur.vial.isin(d.vial)].rename(columns={'sample':'dna'})
link=d[['sample','vial']].merge(pur[['vial','dna','purity','call status']],on='vial',how='left',validate='1:1')
assert link.dna.isna().sum()==10 and link.purity.notna().sum()==460 and (link.loc[link.purity.notna(),'call status']=='called').all()
out(link,'purity_link')
