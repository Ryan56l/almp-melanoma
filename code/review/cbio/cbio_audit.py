"""逐批核对历史 cBioPortal 冻结矩阵。仅输出无标识的批次和汇总信息。"""
from pathlib import Path
import argparse,csv,hashlib,itertools,json,math
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def require(ok,label):
    if not ok:raise ValueError(label)
def audit():
    a=argparse.ArgumentParser()
    a.add_argument('tsv',type=Path)
    a.add_argument('out',type=Path)
    a.add_argument('--samples',type=Path)
    a.add_argument('--subset',type=Path)
    a.add_argument('--original',type=Path)
    v=a.parse_args()
    info=dict(file_sha256=sha(v.tsv),bytes=v.tsv.stat().st_size)
    require(info['file_sha256']=='9ab78f1dd1f475f06cf3cb6db97b1bd29628be0fc760c96fbe7fed8932476b7f','frozen hash')
    if v.original:
        info['original_sha256']=sha(v.original)
        require(info['file_sha256']==info['original_sha256'],'archive')
    header=['entrezGeneId','sampleId','patientId','value']
    sample_ids=set()
    if v.samples:
        info['sample_file_sha256']=sha(v.samples)
        ids=json.loads(v.samples.read_text(encoding='utf8'))
        sample_ids=set(ids)
        require(len(ids)==len(sample_ids)==472,'historical list')
        info['list_order_sha256']=hashlib.sha256(('\n'.join(ids)+'\n').encode()).hexdigest()
    subset={}
    if v.subset:
        info['subset_sha256']=sha(v.subset)
        with v.subset.open(encoding='utf-8-sig',newline='') as f:
            r=csv.reader(f,delimiter='\t');require(next(r)==header,'subset header')
            for g,s,p,x in r:
                require((g,s) not in subset,'subset duplicate')
                subset[g,s]=(p,float(x))
        info['subset_rows']=len(subset);subsetgenes={g for g,s in subset}
    seen={};batch=[];genes=[];n=0;overlap=0;badv=0
    with v.tsv.open(encoding='utf-8-sig',newline='') as f:
        r=csv.reader(f,delimiter='\t');require(next(r)==header,'header')
        for j in range(51):
            m=400 if j<50 else 339
            b={}
            for g,s,p,x in itertools.islice(r,472*m):
                x=float(x)
                require(math.isfinite(x) and x>=0,'invalid value')
                require(seen.setdefault(s,p)==p,'patient mismatch')
                if g not in b:b[g]=set()
                b[g].add(s);n+=1
                if subset and g in subsetgenes and (g,s) in subset:
                    overlap+=1
                    badv+=int(subset[g,s]!=(p,x))
            if not sample_ids:sample_ids=set(seen)
            require(len(b)==m and len(sample_ids)==472 and all(t==sample_ids for t in b.values()),'batch %d grid'%(j+1))
            ids=sorted(map(int,b))
            require(not genes or ids[0]>genes[-1],'batch ordering')
            genes.extend(ids)
            batch.append([j+1,len(ids),len(ids)*472,ids[0],ids[-1],hashlib.sha256(('\n'.join(map(str,ids))+'\n').encode()).hexdigest()])
        require(next(r,None)==None and n==9600008 and len(genes)==len(set(genes))==20339,'grid size')
    info.update(batches=len(batch),rows=n,genes=len(genes),samples=len(seen),patients=len(set(seen.values())),nonfinite_or_negative=0,missing_or_duplicate_keys=0)
    if v.samples: info['samples_confirmed']=len(sample_ids)
    if v.subset:info.update(subset_genes=len(subsetgenes),overlap=overlap,discordant_patient_or_value=badv)
    v.out.mkdir(parents=True,exist_ok=False)
    for fname,fields,rows in [('batches.tsv',['batch','genes','records','first_entrez','last_entrez','gene_list_sha256'],batch),
        ('gene_ids.tsv',['batch','entrezGeneId'],[(k//400+1,g) for k,g in enumerate(genes)]),
        ('summary.tsv',['field','value'],info.items())]:
        with (v.out/fname).open('x',encoding='utf8',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(fields);w.writerows(rows)
    print(info)
if __name__=='__main__': audit()
