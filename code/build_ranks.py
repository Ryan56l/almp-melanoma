# 从完整运行的输出生成仅保留秩次和研究内分组的统计复核数据
from pathlib import Path as P
import sys,pandas as pd,shutil
src=P(sys.argv[1])
dest=P(sys.argv[2])
dest.mkdir(parents=True)
def read(k):return pd.read_csv(src/(k+'.tsv'),sep='\t',float_precision='round_trip',dtype={'patient':str,'type':str})
def save(t,k):
 t.to_csv(dest/(k+'.tsv'),index=False,sep='\t',mode='x',na_rep='NA')
def code(a):return pd.factorize(a)[0]+1
d=read('main_scores')
s=dict(zip(d['sample'],code(d['sample'])))
def measurements(a,cols,extra):
 x=a[cols].rank()
 x['patient']=code(a.patient)
 for k in extra:x[k]=a[k]
 return x
cols=['core','full','core_log','full_log','core_z','full_z','fib']
m=measurements(d,cols,['type'])
m['sample']=m['vial']=d['sample'].map(s)
save(m,'main_scores')
q=read('purity_link')
y=q[['purity']].rank()
y['sample']=y['vial']=q['sample'].map(s)
assert y['sample'].notna().all()
save(y,'purity_link')
v=read('modules').set_index('sample').rank()
v.index=v.index.map(s)
save(v.reset_index(),'modules')
save(read('members')[['set','marker']],'members')
for n in ['GSE65904','GSE46517']:
 b=[]
 for name,a in read(n+'_scores').groupby('cohort',sort=False):
  c=measurements(a,cols+['core_id','full_id'] if n=='GSE65904' else ['core','full','fib'],['cohort'])
  if n=='GSE65904':c['tissue']=a.tissue.where((a.tissue=='Lymph node')&(a.cohort==n),'Other')
  b.append(c)
 save(pd.concat(b),n+'_scores')
shutil.copyfile(src/'reference_draws.tsv',dest/'reference_draws.tsv')
