# 仅导出本次输入重建的 GEO 矩阵，供独立 R 程序分开核查聚合与排名
import sys
from pathlib import Path as P
# 复用评分脚本中的探针筛选部分。禁止执行其主流程或更改已有输出
import numpy as np,pandas as pd,io,csv,gzip
O=P(sys.argv[1])
I=P('inputs')
def read(f,**kw):return pd.read_csv(I/f,sep='\t',**kw)
def out(*args):pass
def external(Y,pairs,meta,tag,sub):
 g=pd.read_csv(O/(tag+'_universe.tsv'),sep='\t').entrez
 Y.loc[g].to_csv(O/(tag+'_python.tsv'),index=False,sep='\t',float_format='%.17g',mode='x')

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
external(Y,set(zip(j.symbol,j.entrez)),meta,'GSE65904',None)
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
external(Y,set(zip(p.symbol,p.entrez)),meta,'GSE46517',None)
