# 逐组复核所有抽样成员，使用独立的按层计数方法
from pathlib import Path as P
import pandas as pd,numpy as np,sys
O=P(sys.argv[1])
def data(k):return pd.read_csv(O/(k+'.tsv'),sep='\t',float_precision='round_trip')
s=data('strata').set_index('entrez');U=data('members')
full=U[U['set']=='full'].entrez;core=U[U['set']=='core'].entrez
markers=data('tables/S2').entrez
a=data('reference_sets');d=data('reference_draws');counts=data('tables/S14')
bal=data('tables/S13')
assert len(a)==25000 and d[['rule','pool','draw']].equals(a[['rule','pool','draw']])
test=[]
def ties(v):
 n=len(v)
 x=np.sort(v)
 return np.ceil(5*(np.searchsorted(x,v,side='left')+np.searchsorted(x,v,side='right'))/n).astype(int)
m=ties(s['mean']);f=s.positive.values
b=np.full(len(s),11);b[f<1]=ties(f[f<1])
for k,v in zip(['primary','pooled','variance'],[b,ties(f),ties(s.sd)]):
 assert (s[k]==m*100+v).all()
for (r,k),q in a.groupby(['rule','pool']):
 y=np.fromstring(' '.join(q.drawn_entrez),sep=' ',dtype=np.int64).reshape(len(q),-1)
 assert len(y)==5000 and not np.isin(y,markers).any() and (np.diff(np.sort(y),axis=1)>0).all()
 if k=='within':assert np.isin(y,full).all() and not np.isin(y,core).any()
 else:assert not np.isin(y,full).any()
 h=counts[(counts.rule==r)&(counts.pool==k)]
 exp=np.repeat(h.stratum.values,np.minimum(h.required,h.available).to_numpy())
 assert np.isin(y,s.index).all()
 z=s[r].values[s.index.get_indexer(y.ravel())].reshape(y.shape)
 assert (np.sort(z[:,:len(exp)],axis=1)==np.sort(exp)).all()
 assert y.shape[1]-len(exp)==sum(h.deficit)
 # 按需用与供给独立核验层号
 target=full[~full.isin(core)] if k=='expanded' else core
 pool=full[~full.isin(core)] if k=='within' else s.index[~s.index.isin(full) & ~s.index.isin(markers)]
 assert set(h.stratum)==set(s.loc[target,r])
 for row in h.itertuples():
  assert row.required==(s.loc[target,r]==row.stratum).sum()
  assert row.available==(s.loc[pool,r]==row.stratum).sum()
  assert row.deficit==max(row.required-row.available,0)
 ids,freq=np.unique(y,return_counts=True)
 use=data('reference_usage')
 use=use[(use.rule==r)&(use.pool==k)].sort_values('entrez')
 assert np.array_equal(ids,use.entrez) and np.array_equal(freq,use.appearances)
 for name,feature in [('mean_log','mean'),('positive_fraction','positive'),('mean_gene_sd','sd')]:
  values=s[feature].values[s.index.get_indexer(y.ravel())].reshape(y.shape).mean(1)
  obs=s.loc[target,feature].mean()
  match=bal[(bal.rule==r)&(bal.pool==k)&(bal.feature==name)].iloc[0]
  assert np.allclose([obs,*np.quantile(values,[.025,.5,.975])],[match.actual,match.q025,match['median'],match.q975],rtol=0,atol=1e-12)
 w=bal[(bal.rule==r)&(bal.pool==k)].iloc[0]
 assert max(freq)==w.max_reuse and len(freq)==w.unique_sampled
 test.append((r,k,len(q),y.shape[1],sum(h.deficit),max(freq),sum(freq==5000)))
for t in test:print(*t)
print('Rows positive in every specimen',sum(f==1),'of additions',sum(s.loc[full[~full.isin(core)],'positive']==1))
