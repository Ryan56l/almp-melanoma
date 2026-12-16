"""只使用现时公共列表的首个样本核对基因范围，不向 API 传递本地记录。"""
import csv,subprocess,sys,json,hashlib,datetime
from pathlib import Path
p=Path(sys.argv[1]);out=Path(sys.argv[2])
key='skcm_tcga_rna_seq_v2_mrna'
base='https://www.cbioportal.org/api/'
def query(url,body=None):
 c=['curl','--compressed','-fsS','--max-time','200','--retry-all-errors','--retry','2','-H','Accept: application/json']
 if body is not None:c+=['-H','Content-Type: application/json','--data-binary','@-']
 raw=subprocess.check_output(c+[base+url],input=json.dumps(body).encode() if body else None)
 return json.loads(raw)
ids=query('sample-lists/'+key)['sampleIds']
if hashlib.sha256(('\n'.join(ids)+'\n').encode()).hexdigest()!='3ed4265283994b51a4d12bee65e826dbe303a691a63f5fc111b42fa7579eca53':raise ValueError('Current sample order has changed')
y=query('molecular-profiles/'+key+'/molecular-data/fetch?projection=SUMMARY',{'sampleIds':[ids[0]]})
genes=sorted({int(u['entrezGeneId']) for u in y})
with p.open(encoding='utf8') as f: frozen=[int(a['entrezGeneId']) for a in csv.DictReader(f,delimiter='\t')]
r={'checked_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'unique_genes':len(genes),'rows':len(y),'same_genes':genes==frozen}
print(r)
with out.open('x',encoding='utf8') as h:json.dump(r,h,indent=2)
