from pathlib import Path
import sys
b,mapfile,base,out=map(Path,sys.argv[1:])
out.mkdir()
import pandas as pd,numpy as np,hashlib,io
from scipy.stats import rankdata,spearmanr
f=b.parent/'inputs/TCGA-SKCM.star_tpm.tsv.gz'
assert hashlib.file_digest(f.open('rb'),'sha256').hexdigest() in (base/'code/review/inputs.tsv').read_text()
m=pd.read_csv(b/'members.tsv',sep='\t')
q=pd.read_csv(mapfile,sep='\t')
t=pd.read_csv(b/'main_scores.tsv',sep='\t')
x=pd.read_csv(f,sep='\t',index_col=0,float_precision='round_trip')[t.vial]
x.index=x.index.str.split('.').str[0]
idmap=q.set_index('entrez').ensembl
core=idmap.loc[m.entrez[m.set=='core']]
full=idmap.loc[m.entrez[m.set=='full']].drop(27141)
ref=pd.read_csv(base/'supplementary/S2.tsv',sep='\t')
y=x.loc[ref.ensembl].mean().values
assert np.max(abs(y-t.fib))<1e-8

# 严格交集保证成员不变，另保留304基因与原分析对照
strict=q.shared_variable&q.global_unique
groups={}
for k in ['core','full','EMT_clean','ECM_clean']:
 groups[k]=idmap.loc[m.entrez[(m.set==k)&m.entrez.isin(q.entrez[strict])]]
groups['parent304']=full
assert list(map(len,groups.values()))==[22,302,193,313,304]
assert all(not set(a)&set(ref.ensembl) for a in groups.values())
rng=np.random.default_rng(20261221)
g=pd.factorize(t.patient)[0]
assert len(g)==472 and g.max()==468
w=rng.multinomial(469,np.ones(469)/469,5000)[:,g]
def norm(v):
 order=np.argsort(v,kind='stable')
 _,loc,cnt=np.unique(v[order],return_index=True,return_counts=True)
 h=np.add.reduceat(w[:,order],loc,axis=1)
 r=np.repeat(h.cumsum(1)-h/2,cnt,axis=1)[:,np.argsort(order)]-w.sum(1)[:,None]/2
 r*=np.sqrt(w)
 return r/np.linalg.norm(r,axis=1,keepdims=True)
Y=norm(y)
rows=[];D={}
for label,mask in [('All',np.ones(len(x),bool)),('Variable',np.ptp(x.values,axis=1)>0),('Shared',x.index.isin(q.ensembl[q.shared_variable])),('Strict',x.index.isin(q.ensembl[strict]))]:
 a=x.loc[mask];n=len(a)
 ix=[np.where(a.index.isin(ls))[0] for ls in groups.values()]
 assert [len(j) for j in ix]==[22,302,193,313,302 if label=='Strict' else 304]
 vals=[]
 for col in a.values.T:
  ranks=rankdata(col).astype(int)
  pos=np.argsort(np.argsort(-ranks,kind='stable'))+1
  vals.append([np.average(n+1-pos[j],weights=ranks[j]**.25)-(n*(n+1)/2-(n+1-pos[j]).sum())/(n-len(j)) for j in ix])
 vals=np.array(vals)
 # 独立核验积分公式及前20次患者重抽样
 for h in [0,100,471]:
  r=pd.Series(a.values[:,h]).rank().to_numpy().astype(int)
  order=np.argsort(-r,kind='stable')
  for k,j in enumerate(ix):
   hit=np.isin(order,j);mass=hit*r[order]**.25
   assert abs(np.cumsum(mass/mass.sum()-(~hit)/(~hit).sum()).sum()-vals[h,k])<1e-5
 stats={}
 for name,v in zip(groups,vals.T):
  stats[name]=np.r_[spearmanr(v,y).statistic,(norm(v)*Y).sum(1)]
  for i in range(20):
   j=np.repeat(np.arange(472),w[i])
   assert abs(spearmanr(v[j],y[j]).statistic-stats[name][i+1])<1e-10
 stats['delta302']=stats['core']-stats['full']
 if label!='Strict':stats['delta304']=stats['core']-stats['parent304']
 else:del stats['parent304']
 if not D:D=stats
 for k,s in stats.items():
  c=s-D[k]
  rows.append([label,n,k,len(groups[k]) if k in groups else 0,s[0],*np.quantile(s[1:],[.025,.975]),c[0],*np.quantile(c[1:],[.025,.975])])
 print(label,n,flush=True)
df=pd.DataFrame(rows,columns='background genes metric members estimate low high change change_low change_high'.split())
for ext,sep in [('tsv','\t'),('csv',',')]:df.to_csv(out/('S22.'+ext),sep=sep,index=False,float_format='%.12g')
