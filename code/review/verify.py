"""校验代码、补表或授权后本地提供的冻结输入。仅读取文件。"""
import argparse,hashlib,csv,sys
from pathlib import Path
def digest(f):
    with f.open("rb") as x:return hashlib.file_digest(x,"sha256").hexdigest()
def check(f,expected):
    if not f.is_file() or digest(f)!=expected:
        raise SystemExit("Missing or changed file: "+f.name)
def bundle(folder):
    rows=(folder/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines()
    for row in rows:
        value,name=row.split('  ',1)
        check(folder/name,value)
    print(folder.name,"verified:",len(rows))
def project(path):
    # 仅发布独立定义的核心、效应分子及参照标志物。剔除所有通路标签。
    import io
    out=io.StringIO()
    with path.open(encoding='utf8',newline='') as h:
        reader=csv.DictReader(h,delimiter='\t')
        w=csv.DictWriter(out,fieldnames=[k for k in reader.fieldnames if k!='KEGG'],delimiter='\t',lineterminator='\n')
        w.writeheader()
        for row in reader:
            row.pop('KEGG')
            row['segment']='+'.join(k for k in row['segment'].split('+') if k!='KEGG')
            if row['segment']:w.writerow(row)
    return out.getvalue()

ap=argparse.ArgumentParser()
ap.add_argument('tables',type=Path)
ap.add_argument('--inputs',type=Path)
ap.add_argument('--geo',type=Path)
ap.add_argument('--results',type=Path)
ap.add_argument('--scale',type=Path)
args=ap.parse_args()
code=Path(__file__).resolve().parents[1]
bundle(code);bundle(args.tables)
rows=list(csv.DictReader((code/'manifest.tsv').open(encoding='utf8'),delimiter='\t'))
inputs={Path(r['file']).name:r['sha256'] for r in rows if r['file'].startswith('inputs/')}
if len(inputs)!=14:raise ValueError('manifest')
for r in rows:
    if not r['file'].startswith('inputs/'):check(code/r['file'],r['sha256'])
if args.inputs:
    for k,v in inputs.items():check(args.inputs/k,v)
    print("14 frozen inputs verified")
if args.geo:
    check(args.geo,inputs['GSE72056.txt.gz'])
    print("GSE72056 verified")
if args.results:
    for i in range(1,15):
        name=f'S{i}.tsv'
        f=args.results/'tables'/name
        if i==1:
            if digest(f)!='2fcd2f47b34256c4112e8e1ab794b04e1a4c6e2f5c30363a5c417da066b0aee1':raise ValueError('Full S1 digest')
            if project(f)!=(args.tables/name).read_text(encoding='utf8'):raise ValueError('Public S1')
        elif i!=11:check(f,digest(args.tables/name))
        else:
            # 将患者原编号按首次出现顺序转换成投稿表编号，不输出对应关系。
            with f.open(encoding='utf8') as x:
                text=next(x);ids={}
                for line in x:
                    k,rest=line.split('\t',1)
                    text+=ids.setdefault(k,'P%02d'%(len(ids)+1))+'\t'+rest
            if len(ids)!=19 or text!=(args.tables/name).read_text(encoding='utf8'):raise ValueError('S11')
    print('S1-S14 verified after S1 projection and S11 relabelling')
if args.scale:
    for n in ('S15_TCGA','S16_scale','S17_GEO','S18_D','S19_decomposition'):
        check(args.scale/(n+'.tsv'),digest(args.tables/(n+'.tsv')))
    print('S15-S19 verified')
