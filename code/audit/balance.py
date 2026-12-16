# 独立核对 S13 的共变指标，并计算只含可变基因的扩充分布
from pathlib import Path as P
import sys,pandas as pd,numpy as np
D=P(sys.argv[1]);O=D/'results'
def rd(k):return pd.read_csv(O/(k+'.tsv'),sep='\t',float_precision='round_trip')
df=pd.read_csv(D/'inputs/full_mrna_data.tsv',sep='\t',usecols=['entrezGeneId','sampleId','value'],dtype={'sampleId':'category'})
s=rd('strata').set_index('entrez')
Y=np.log2(1+df.pivot(index='entrezGeneId',columns='sampleId',values='value').loc[s.index].values)
del df
sd=Y.std(axis=1,ddof=1)
assert np.allclose(sd,s.sd,atol=1e-12,rtol=0)
Y-=Y.mean(1)[:,None]
Y[sd<1e-15]=0
Y/=np.maximum(sd,1e-15)[:,None]
b=rd('tables/S13');sets=rd('reference_sets')
m=rd('members')
f=m[m['set']=='full'].entrez;c=m[m['set']=='core'].entrez
scores=rd('reference_draws')
print('rule\tpool\tn_variable_only\tlower_tail_expanded\tmax_constant_per_draw\tmax_balance_error')
for (rule,pool),g in sets.groupby(['rule','pool']):
 a=np.fromstring(' '.join(g.drawn_entrez),sep=' ',dtype=np.int64).reshape(len(g),-1)
 ix=s.index.get_indexer(a.ravel()).reshape(a.shape)
 z=(sd[ix]<1e-15).sum(1)
 v=np.array([Y[i].mean(0).std(ddof=1) for i in ix])
 target=f[~f.isin(c)] if pool=='expanded' else c
 h=s.index.get_indexer(target)
 assert (sd[h]>0).all()
 k=b[(b.pool==pool)&(b.rule==rule)&(b.feature=='sd_of_mean_z')].iloc[0]
 err=max(abs(np.array([Y[h].mean(0).std(ddof=1),*np.quantile(v,[.025,.5,.975])])-k[['actual','q025','median','q975']].astype(float).values))
 assert err<1e-12
 print(rule,pool,sum(z==0),sum(scores.loc[g.index[z==0],'rho']<=.04180628150962741) if pool=='expanded' else 'NA',max(z),err,sep='\t')
