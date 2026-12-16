"""新目录离线执行。启动前逐个核验输入与源码。"""
import argparse,os,sys,subprocess,hashlib,csv,shutil
from pathlib import Path as P
a=argparse.ArgumentParser()
a.add_argument('--dest',required=True,type=P)
a.add_argument('--inputs',type=P,default=P(__file__).resolve().parent/'inputs')
x=a.parse_args()
src=P(__file__).resolve().parent;dest=x.dest.resolve()
assert not dest.exists() and not dest.is_relative_to(src)
def sha(f):
 with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
files=list(csv.DictReader((src/'manifest.tsv').open(encoding='utf8'),delimiter='\t'))
for r in files:
 p=P(r['file']);f=x.inputs/p.name if p.parent.name=='inputs' else src/p
 if sha(f)!=r['sha256']:raise ValueError(str(f))
dest.mkdir(parents=True)
for r in files:
 p=P(r['file']);f=x.inputs/p.name if p.parent.name=='inputs' else src/p
 (dest/p).parent.mkdir(parents=True,exist_ok=True)
 shutil.copyfile(f,dest/p)
os.chdir(dest)
P('logs').mkdir();P('tmp').mkdir()
env=dict(os.environ,TEMP=str(dest/'tmp'),TMP=str(dest/'tmp'),TMPDIR=str(dest/'tmp'),LC_ALL='English_United States.utf8' if os.name=='nt' else 'C.UTF-8')
for k in ['expression17.py','statistics17.py','cells.R','independent.R','plots.R']:
 print(k,flush=True)
 args=[sys.executable,'-B','-X','utf8'] if k.endswith('.py') else ['Rscript','--vanilla']
 with open('logs/'+k+'.txt','xb') as f:subprocess.run(args+[k,'results'],env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
assert len(list(P('results/tables').glob('*.tsv')))==14 and len(list(P('results/figures').glob('*.pdf')))==6
print('Complete',dest)
