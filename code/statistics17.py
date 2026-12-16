import sys,numpy as np,pandas as pd
from pathlib import Path as P
O=P(sys.argv[1]);T=O/'tables'
B=5000
rng=np.random.default_rng(20261213)
def rd(n):return pd.read_csv(O/(n+'.tsv'),sep='\t',float_precision='round_trip',dtype={'patient':str,'type':str})
def out(x,n):pd.DataFrame(x).to_csv(T/('S%d.tsv'%n),sep='\t',index=False,mode='x',na_rep='NA',float_format='%.12g')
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
def summary(k,v,**kw):
 assert len(v)==B+1 and np.isfinite(v).all()
 l,h=np.quantile(v[1:],[.025,.975])
 return dict(group=k,**kw,estimate=v[0],low=l,high=h,B=B)
def add(w):return np.vstack([np.ones(w.shape[1]),w])
def run(a,label,rows,w=None,methods=('',),pur=False):
 if w is None:w=weights(a)
 w=add(w);f=unit(a.fib,w)
 def post(x,y,m):
  b=dot(x,f);c=dot(y,f)
  for k,v in zip(['core','full','delta'],[b,c,b-c]):rows.append(summary(label,v,method=m,metric=k,n=len(a),patients=a.patient.nunique()))
  return b-c
 res={}
 for s in methods:
  x=unit(a['core'+s],w);y=unit(a['full'+s],w)
  res[s]=post(x,y,{'':'ssGSEA','_log':'log mean','_z':'z mean','_id':'Entrez only'}[s])
 if pur:
  p=unit(a.purity,w)
  def adj(v):
   q=v-dot(v,p)[:,None]*p
   return q/np.sqrt(dot(q,q))[:,None]
  f=adj(f);v=post(adj(x),adj(y),'adjusted')
  rows.append(summary(label,v-res[''],method='adjusted minus crude',metric='change',n=len(a),patients=a.patient.nunique()))
 return res
d=rd('main_scores');w=weights(d)
a=[];methods=('','_log','_z')
main=run(d,'All',a,w,methods)
p=d.type=='01';m=d.type=='06'
assert len(set(d.patient[p])&set(d.patient[m]))==2
for lab,ix in [('Primary',p),('Metastatic',m)]:run(d[ix],lab,a)
diff=run(d[m],'',[],w[:,m])['']-run(d[p],'',[],w[:,p])['']
a.append(summary('06 minus 01',diff,metric='difference',method='ssGSEA'))
for key,method in [('_log','ssGSEA minus log mean'),('_z','ssGSEA minus z mean')]:
 a.append(summary('All',main['']-main[key],method=method,metric='method difference',n=len(d),patients=d.patient.nunique()))
out(a,3)
b=[];q=d.merge(rd('purity_link').dropna(subset=['purity']),on=['vial','sample'],validate='1:1')
run(q,'Purity subset',b,pur=True);out(b,4)
z=rd('modules').set_index('sample').loc[d['sample']]
members=rd('members')
f=unit(d.fib,add(w))
def R(v):return dot(unit(v,add(w)),f)
core=R(z.core);full=R(z.full);mods=[];om=[];ctrl=[]
assert np.max(abs(main['']-(core-full)))<1e-12
for k in z:
 v=R(z[k]);s=members[members['set']==k]
 if k.startswith('omit_'):target=om
 elif k.startswith(('EMT','ECM')):target=ctrl
 else:target=mods
 row=summary(k,v,genes=len(s),shared=s.marker.sum())
 for lab,t in [('core_minus_set',core-v),('set_minus_full',v-full)]:
  row[lab]=t[0];row[lab+'_low'],row[lab+'_high']=np.quantile(t[1:],[.025,.975])
 target.append(row)
out(mods,5);out(ctrl,6);out(om,7)
rows=[]
for (rule,k),g in rd('reference_draws').groupby(['rule','pool']):
 assert len(g)==5000
 v=g.rho;exp=k=='expanded';target=full[0] if exp else core[0]
 rows.append(dict(rule=rule,pool=k,sets=len(g),size=g['size'].iloc[0],min_fallback=g.fallback.min(),max_fallback=g.fallback.max(),median=v.median(),q025=v.quantile(.025),q975=v.quantile(.975),minimum=v.min(),maximum=v.max(),observed=target,tail='at or below' if exp else 'at or above',count=(v<=target).sum() if exp else (v>=target).sum()))
out(rows,8)
for tag,n in [('GSE65904',9),('GSE46517',10)]:
 a=[];g=rd(tag+'_scores');s=g[g.cohort==tag];t=g[g.cohort!=tag]
 sm=methods+('_id',) if n==9 else ('',)
 u=run(s,tag,a,methods=sm);v=run(t,'TCGA 06' if n==9 else 'TCGA 06+07',a,methods=sm)
 if n==9:
  for l,k in zip(sm,['ssGSEA','log mean','z mean','Entrez only']):
   a.append(summary('TCGA minus GEO',v[l]-u[l],method=k,metric='difference'))
  run(s[s.tissue=='Lymph node'],'Nodes',a)
  # 两队列分别在同一次重采样中比较评分方法，再作队列间对比
  for key,method in [('_log','ssGSEA minus log mean'),('_z','ssGSEA minus z mean')]:
   for cohort,est in [('TCGA 06',v),('GSE65904',u)]:
    a.append(summary(cohort,est['']-est[key],method=method,metric='method difference',n=len(t) if cohort=='TCGA 06' else len(s),patients=len(t) if cohort=='TCGA 06' else len(s)))
   a.append(summary('TCGA minus GEO',(v['']-v[key])-(u['']-u[key]),method=method,metric='interaction'))
 out(a,n)
print('Completed paired analyses',B)
