"""独立校验。仅在新目录写入无病例标识的矩阵与基因列表，供本地 GSVA 使用。"""
import csv
import hashlib
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run Python without -O. Validation checks are required.")

import numpy as np

p = Path(__file__).resolve().parent
old = p.parent / "f2"
source = p.parent / "input" / "hallmark_snapshot.tsv"
out = p.parent / "private" / "gsva_audit" / "raw"
out.mkdir(exist_ok=False, parents=True)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def writelines(path, values):
    with path.open('x', encoding='ascii', newline='\n') as f:
        for v in values:
            print(v, file=f)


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


hall = read_members(source)
assert len(hall) == 50
writelines(out / 'sets.tsv', ('\t'.join([k] + list(map(str, sorted(v)))) for k, v in hall.items()))
checksums = [f'{sha(source)}  {source.name}']
for c in "PKR":
    d = out / c
    d.mkdir()
    file = old / c / "data.npz"
    checksums += [f'{sha(file)}  {c}/data.npz', f'{sha(file.with_name("scores.npz"))}  {c}/scores.npz']
    with np.load(file, allow_pickle=False) as tab:
        u2 = sorted((set(tab['a']) & set(tab['b'])) - {0})
        u3 = sorted(set(tab['t']))
        assert u2 == list(tab['u']) and set(u3) < set(u2) and set(u3) <= set(tab['w'])
        assert all(len(g.intersection(u3)) >= max(15, .7 * len(g)) for g in hall.values())
        assert tab['x'].shape[1] == tab['y'].shape[1]
        writelines(d / 'u2.txt', u2)
        writelines(d / 'u3.txt', u3)
        for matrix_key, gene_key in [('x', 'a'), ('y', 'b')]:
            data = tab[matrix_key]
            genes = tab[gene_key]
            assert len(genes) == data.shape[0] and np.isfinite(data).all()
            assert len(set(genes) - {0}) == int((genes > 0).sum())
            writelines(d / f'{matrix_key}.genes', genes)
            with (d / f'{matrix_key}.bin').open('xb') as f:
                f.write(data.astype('<f8', copy=False).tobytes(order='C'))
writelines(out / 'inputs.sha256', checksums)
print("Prepared", out.name)
