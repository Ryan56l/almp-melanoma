"""校验输入和历史锁，禁止在源数据目录写文件。"""
from pathlib import Path
import csv,hashlib,json
root=Path(__file__).resolve().parent
ready=False

def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def read(path):
    with path.open(encoding='utf-8',newline='') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))

def check_signatures(path):
    source=read(path)
    locked=read(root/'hallmark_checks.tsv')
    if len(source)!=len(locked) or len(locked)!=50:
        raise ValueError('Expected 50 signatures')
    for record,old in zip(source,locked):
        ids=','.join(map(str,sorted(set(map(int,record['ids'].split(','))))))
        if record['name']!=old['name'] or ids!=record['ids'] or hashlib.sha256(ids.encode()).hexdigest()!=old['member_sha256']:
            raise ValueError('Signature mismatch: '+old['name'])

def initialize(args):
    global I,P,db,snap,ready,geo
    if not __debug__:raise RuntimeError('Python assertions are required')
    I=args.source.resolve()
    db=(args.db or I/'org.Hs.eg.sqlite').resolve()
    snap=(args.hallmark or I/'hallmark_snapshot.tsv').resolve()
    geo=(args.geo_matrix or I/'GSE65904.gz').resolve()
    P=args.out.resolve()/'f2'
    if P.is_relative_to(I) or I.is_relative_to(P):
        raise ValueError('Keep source data separate from f2 outputs')
    H=root/'history'
    original=json.loads((H/'freeze.json').read_bytes())['sha256']
    lock=json.loads((H/'plan.lock.json').read_bytes())['sha256']
    for name,val in lock.items():
        if Path(name).name in {'10_protocol.md','01_plan.md','freeze.json'}:
            assert digest(H/Path(name).name)==val
    assert digest(H/'10_protocol.md')==original['10_protocol.md']
    assert digest(root/'stats.py')==original['10_stat.py']
    audit=[]
    for record in read(root/'inputs.tsv'):
        rel=record['path']
        obj={'org.Hs.eg.sqlite':db,'hallmark_snapshot.tsv':snap}.get(rel,I/rel)
        check=original[Path(rel).name]
        assert check==record['sha256']
        actual=digest(obj)
        if rel=='hallmark_snapshot.tsv':
            check_signatures(obj)
            if actual!=check:
                print('Hallmark file differs bytewise. All 50 identifiers and member sets matched.')
        elif actual!=check:
            raise ValueError('File checksum differs from original: '+rel)
        audit.append([rel,actual,actual==check])
    for pattern in ['bcm-pdac*gz','bcm-ccrcc*gz','washu-pdac*gz','washu-ccrcc*gz','mssm*gz','GSE86562_norm*gz','GSE86564_norm*gz']:
        res=list((I if pattern.startswith('GSE') else I/'cptac').glob(pattern))
        if len(res)!=1:raise ValueError('Ambiguous or missing input: '+pattern)
    if len(audit)!=15:raise ValueError('Expected 15 source files')
    if args.extra_geo:
        for record in read(root/'extra_inputs.tsv'):
            rel=record['path']
            obs=digest(geo if rel=='GSE65904.gz' else I/rel)
            assert obs==record['sha256']
            audit.append([rel,obs,True])
    ready=True
    return audit
