"""仅导入 F2 需要的双向唯一注释和集合映射。"""
import sqlite3
import pandas as pd
import settings as L
def tab(f):return pd.read_csv(f,sep='\t',float_precision='round_trip')
def out(df,f):df.to_csv(f,sep='\t',mode='x',index=False,float_format='%.14g')
def mapping(sym=False):
    tag,table=('symbol','gene_info') if sym else ('ensembl_id','ensembl')
    with sqlite3.connect(L.db.resolve().as_uri()+'?mode=ro',uri=True) as db:
        a=pd.read_sql_query('SELECT DISTINCT '+tag+' as key,gene_id as id FROM '+table+' JOIN genes USING(_id)',db)
    a=a[~a.key.duplicated(False)&~a.id.duplicated(False)]
    return dict(zip(a.key,a.id.astype(int)))
def groups(common):
    h=tab(L.snap);d={};rows=[]
    for t in h.itertuples():
        g=set(map(int,t.ids.split(',')));v=g&common
        yes=len(v)>=15 and len(v)*10>=len(g)*7
        if yes:d[t.name]=v
        rows.append(dict(signature=t.name,original=len(g),retained=len(v),coverage=len(v)/len(g),eligible=yes))
    return d,pd.DataFrame(rows)
