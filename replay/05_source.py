"""独立回读原始文件，仅输出项目级配对矩阵和签名组成的核验统计。"""
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run Python without -O. Validation checks are required.")
import re
import sqlite3
import numpy as np
import pandas as pd

p = Path(__file__).resolve().parent
old = p.parent / "f2"
src = p.parent / "input"
db = src / "org.Hs.eg.sqlite"
snap = src / "hallmark_snapshot.tsv"
frozen = json.loads((p.parent/'core'/'history'/'freeze.json').read_text(encoding='utf-8'))['sha256']
compared = set()


def frozen_file(path):
    with path.open('rb') as f:
        assert hashlib.file_digest(f, 'sha256').hexdigest() == frozen[path.name]
    compared.add(path.name)
    return path


def inventory(gse, gpl):
    with gzip.open(frozen_file(src/f'{gse}.gz'), 'rt', encoding='latin1') as f:
        probes = []
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                assert next(f).startswith('"ID_REF"')
                break
        for line in f:
            if line.startswith('!series_matrix_table_end'):
                break
            probes.append(line.split('\t',1)[0].strip('"'))
    gp = pd.read_csv(frozen_file(src/f'{gpl}.tsv'), sep='\t', encoding='latin1', quoting=csv.QUOTE_NONE,
                     usecols=['ID','ENTREZ_GENE_ID'], dtype=str, keep_default_na=False).set_index('ID')
    assert gp.index.is_unique and len(probes) == len(set(probes))
    ids = gp.loc[probes,'ENTREZ_GENE_ID']
    return set(ids[ids.str.fullmatch('[1-9][0-9]*')].map(int))


def gse(g):
    data = {}
    with gzip.open(frozen_file(src/f'{g}.gz'), 'rt', encoding='utf-8') as f:
        for row in csv.reader(f, delimiter='\t'):
            if row and row[0] in ('!Sample_title','!Sample_geo_accession','!Sample_source_name_ch1'):
                data[row[0]] = row[1:]
            if len(data)==3:
                break
    def us(x):
        tags = re.findall(r'US-[0-9]+',x)
        assert len(tags)==1
        return tags[0]
    ids = [us(x) for x in data['!Sample_title']]
    assert ids == [us(x) for x in data['!Sample_source_name_ch1']]
    keys = data['!Sample_geo_accession']
    assert len(ids) == len(set(ids)) == len(set(keys)) == len(keys)
    mat = pd.read_csv(frozen_file(next(src.glob(g+'_norm_counts*gz'))), sep='\t', index_col=0, float_precision='round_trip')
    assert set(mat.columns) == set(keys)
    mat = mat.rename(columns=dict(zip(keys, ids)))
    assert mat.index.is_unique
    return mat.index.to_numpy(dtype=np.int64), mat


def cptac(prefix, cancer, end):
    f = frozen_file(next((src/'cptac').glob(f'{prefix}-{cancer}-*gz')))
    mat = pd.read_csv(f, sep='\t', index_col=0, float_precision='round_trip')
    assert mat.index.is_unique and mat.columns.is_unique
    mat = mat.loc[:,[col.endswith(end) for col in mat.columns]]
    mat.columns = [col.removesuffix(end) for col in mat.columns]
    vals = [mapping.get(gene.split('.')[0], 0) for gene in mat.index]
    counts = Counter(vals)
    return np.array([v if counts[v] == 1 else 0 for v in vals]), mat


with sqlite3.connect(frozen_file(db).as_uri()+'?mode=ro', uri=True) as con:
    records = {(e, int(g)) for e, g in con.execute(
        "SELECT ensembl_id, gene_id FROM genes JOIN ensembl ON genes._id = ensembl._id")}
freq_e, freq_g = Counter(e for e, g in records), Counter(g for e, g in records)
mapping = {e:g for e,g in records if freq_e[e]==1 and freq_g[g]==1}
def read_members(path):
    # 比较每个签名的历史成员摘要，允许经 GMT 重建时来源列不同。
    with (p.parent/'core'/'hallmark_checks.tsv').open(encoding='utf-8-sig', newline='') as f:
        anchor = list(csv.DictReader(f, delimiter='\t'))
    with path.open(encoding='utf-8-sig', newline='') as f:
        snapshot = list(csv.DictReader(f, delimiter='\t'))
    assert len(anchor) == len(snapshot) == 50
    groups = {}
    for record, expected in zip(snapshot, anchor):
        name = record['name']
        values = set(map(int, record['ids'].split(',')))
        canonical = ','.join(map(str, sorted(values)))
        assert name == expected['name'] and name not in groups and min(values) > 0
        assert len(values) == int(expected['n'])
        assert hashlib.sha256(canonical.encode('ascii')).hexdigest() == expected['member_sha256']
        groups[name] = values
    return groups


sets = read_members(snap)
compared.add(snap.name)
assert len(sets) == 50
qc = []
m = inventory('GSE2034','GPL96')
w = inventory('GSE64555','GPL570')
clinic = pd.read_csv(frozen_file(next((src/'cptac').glob('mssm*.gz'))), sep='\t', usecols=['case_id','tumor_code'])
for c, short, code in [('P','pdac','PDA'), ('K','ccrcc','CCRCC'), ('R',None,None)]:
    if c=='R':
        (a, x), (b, y) = gse('GSE86562'), gse('GSE86564')
    else:
        (a, x), (b, y) = cptac('bcm', short, '_T'), cptac('washu', short, '-T')
    matched = sorted(x.columns.intersection(y.columns))
    if code:
        codes = clinic[clinic.tumor_code==code].case_id
        assert codes.is_unique and set(matched) <= set(codes)
    n = len(matched)
    left = x[matched].to_numpy(dtype=float)
    right = y[matched].to_numpy(dtype=float)
    filt_l = np.isfinite(left).all(axis=1)
    filt_r = np.isfinite(right).all(axis=1)
    left, right, a, b = left[filt_l], right[filt_r], a[filt_l], b[filt_r]
    u2 = (set(a)&set(b))-{0}
    u3 = u2 & m
    wide = u2 & w
    assert u3 <= wide
    with np.load(old/c/'data.npz',allow_pickle=False) as base:
        assert np.array_equal(left,base['x']) and np.array_equal(right,base['y'])
        assert np.array_equal(a,base['a']) and np.array_equal(b,base['b'])
        assert u2==set(base['u']) and u3==set(base['t']) and wide==set(base['w'])
    # 主流程重新生成的 R 抽检输入给出了全部签名在六种行顺序中的精确成员位置。
    verified = 0
    for side, mapped in [('a',a),('b',b)]:
        for state, rows in [('',mapped), ('2',mapped[np.isin(mapped,list(u2))]), ('3',mapped[np.isin(mapped,list(u3))])]:
            input_file = old/'input'/f'R_{c}'/(side+state)/'sets.txt'
            lines = input_file.read_text().splitlines()
            assert len(lines)==50
            for line, (name, orig) in zip(lines, sets.items()):
                label, *indices = line.split()
                frozen_ids = {rows[int(v[1:])-1] for v in indices}
                assert name==label and frozen_ids==orig&u3 and len(frozen_ids)==len(indices)
                verified += 1
    qc.append(dict(project=c, paired=n, left_rows=len(a), right_rows=len(b), identical_expression_values=left.size+right.size,
                   intersection2=len(u2), intersection3=len(u3), wide=len(wide), third_inventory=len(m),
                   wide_inventory=len(w), U3_outside_W=len(u3-wide), unique_M2_outside_W=len((set.union(*sets.values()) & u2)-wide),
                   exact_M3_comparisons=verified))
    print(qc[-1], flush=True)
assert len(compared)==15
pd.DataFrame(qc).to_csv(p.parent / "gsva_inputs.tsv", sep='\t', mode='x', index=False)
