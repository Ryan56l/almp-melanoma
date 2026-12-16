"""只导出与公开版本匹配的 S1–S14。需要相邻的 supplementary 供校验。"""
import csv, hashlib, io, sys
from pathlib import Path
src=Path(sys.argv[1]);dest=Path(sys.argv[2])
public=Path(__file__).resolve().parent.parent/'supplementary'
if dest.exists():raise FileExistsError(dest)
def sha(f):
    with f.open('rb') as g:return hashlib.file_digest(g,'sha256').hexdigest()
def selected(path):
    # 核实原始结果版本，按可公开范围筛选并去除通路列。
    if sha(path)!='2fcd2f47b34256c4112e8e1ab794b04e1a4c6e2f5c30363a5c417da066b0aee1':
        raise ValueError('Unexpected full S1. No export.')
    out=io.StringIO()
    with path.open(encoding='utf8',newline='') as h:
        reader=csv.DictReader(h,delimiter='\t')
        w=csv.DictWriter(out,fieldnames=[k for k in reader.fieldnames if k!='KEGG'],delimiter='\t',lineterminator='\n')
        w.writeheader()
        for row in reader:
            row.pop('KEGG')
            row['segment']='+'.join(k for k in row['segment'].split('+') if k!='KEGG')
            if row['segment'] in ('core','effector','marker'):w.writerow(row)
    return out.getvalue().encode('utf8')
def groups(path):
    ids={}
    with path.open(encoding='utf8') as h:
        text=next(h)
        for line in h:
            key,rest=line.split('\t',1)
            text+=ids.setdefault(key,'P%02d'%(len(ids)+1))+'\t'+rest
    if len(ids)!=19:raise ValueError('Unexpected S11')
    return text.encode('utf8')
results={}
for i in range(1,15):
    name='S%d.tsv'%i
    f=src/name
    content=selected(f) if i==1 else groups(f) if i==11 else f.read_bytes()
    if content!=(public/name).read_bytes():raise ValueError('Release mismatch: '+name)
    results[name]=content
# 只有全部表和本次公开版完全一致时才新建输出文件夹。
dest.mkdir(parents=True,exist_ok=False)
for n,data in results.items():
    with (dest/n).open('xb') as h:h.write(data)
print('PASS: S1-S14 match the publication copies.')
