"""从合法取得的原始文件生成输入表，校验后仅写入全新文件。"""
import argparse,csv,gzip,hashlib,re
from pathlib import Path
import settings as s

def save(path,blob):
    if path.exists():
        if path.read_bytes()!=blob:raise FileExistsError('Conflicting file: '+path.name)
        return
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open('xb') as dest:
        dest.write(blob)

def platform(path,target):
    with gzip.open(path,'rb') as fh:
        for line in fh:
            if line.startswith(b'!platform_table_begin'):break
        else:raise ValueError('Missing platform_table_begin marker')
        lines=[]
        for line in fh:
            if line.startswith(b'!platform_table_end'):break
            lines.append(line)
        else:raise ValueError('Missing platform_table_end marker')
    b=b''.join(lines).strip()+b'\n'
    expected={r['path']:r['sha256'] for r in s.read(s.root/'inputs.tsv')}
    if hashlib.sha256(b).hexdigest()!=expected[target.name]:
        raise ValueError('Platform content differs from the historical file: '+target.name)
    save(target,b)

def hallmark(gmt,html,target):
    locked=s.read(s.root/'hallmark_checks.tsv')
    gsets={}
    if gmt:
        with gmt.open(encoding='utf-8-sig',newline='') as f:
            for row in csv.reader(f,delimiter='\t'):
                if not row:continue
                if row[0] in gsets:raise ValueError('Duplicate name in GMT')
                gsets[row[0]]=row[2:]
        if set(gsets)!={r['name'] for r in locked}:raise ValueError('Use an H-only human Entrez GMT')
        print('GMT SHA-256',s.digest(gmt))
    rows=['name\turl\thtml_sha256\tids']
    for old in locked:
        name=old['name']
        if html:
            b=(html/(name+'.html')).read_bytes()
            h=hashlib.sha256(b).hexdigest()
            ids=re.findall(r'gene/(\d+)[\'"]\s+title=[\'"]view NCBI entry for Entrez gene id',b.decode('latin1'))
        else:
            h='GMT'
            ids=gsets[name]
        members=','.join(map(str,sorted(set(map(int,ids)))))
        if hashlib.sha256(members.encode()).hexdigest()!=old['member_sha256']:
            raise ValueError('Historical membership not reproduced: '+name)
        rows.append('\t'.join([name,old['url'],h,members]))
    save(target,('\n'.join(rows)+'\n').encode())
    s.check_signatures(target)
    print('All 50 memberships matched. Original file digest reproduced:',s.digest(target)==
          next(r['sha256'] for r in s.read(s.root/'inputs.tsv') if r['path']==target.name))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,required=True)
    both=p.add_mutually_exclusive_group()
    both.add_argument('--gmt',type=Path)
    both.add_argument('--html',type=Path)
    p.add_argument('--soft',type=Path)
    a=p.parse_args()
    if not (a.gmt or a.html or a.soft):p.error('Specify --soft and/or one of --gmt, --html')
    if a.soft:
        for platform_id in ['GPL96','GPL570']:
            platform(a.soft/(platform_id+'_family.soft.gz'),a.source/(platform_id+'.tsv'))
    if a.gmt or a.html:hallmark(a.gmt,a.html,a.source/'hallmark_snapshot.tsv')
if __name__=='__main__':main()
