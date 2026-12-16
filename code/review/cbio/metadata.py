"""对照现时 API 元数据，仅保存不含样本编号的结果。"""
import hashlib,json,subprocess,sys
from pathlib import Path
from datetime import datetime,timezone
out=Path(sys.argv[1])
profile='skcm_tcga_rna_seq_v2_mrna'
def get(path):
 raw=subprocess.check_output(['curl.exe' if sys.platform=='win32' else 'curl','--fail','-sS','--max-time','45','--retry-all-errors','--retry','4','https://www.cbioportal.org/api/'+path+'/'+profile])
 return json.loads(raw)
m=get('molecular-profiles')
s=get('sample-lists')
x={k:m[k] for k in ['molecularProfileId','studyId','datatype','molecularAlterationType','name']}
x.update({k:s[k] for k in ['sampleListId','sampleCount'] if k in s})
x['checked_utc']=datetime.now(timezone.utc).isoformat()
ids=s['sampleIds']
x['n_unique']=len(set(ids))
def digest(a):return hashlib.sha256(('\n'.join(a)+'\n').encode()).hexdigest()
x['sorted_digest']=digest(sorted(ids))
x['order_digest']=digest(ids)
if len(sys.argv)>2:
 historic=json.loads(Path(sys.argv[2]).read_text(encoding='utf8'))
 x['same_set']=set(historic)==set(ids)
 x['same_order']=historic==ids
 x['archived_sorted_digest']=digest(sorted(historic))
with out.open('x',encoding='utf8') as f:json.dump(x,f,indent=2)
print(x)
