"""核对匿名项目的 GSVA 分值和名单，独立从集合运算复算签名、项目与分母统计。"""
import hashlib
import json
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run Python without -O. Validation checks are required.")
import numpy as np
import pandas as pd

p = Path(__file__).resolve().parent
old = p.parent / "f2"
d = p.parent / "private" / "gsva_audit" / "raw"
out = p.parent / "gsva_summary"
out.mkdir()
# 历史锁用于核对原始方案，跨平台生成的二进制缓存仅比较数值。
history = p.parent / 'core' / 'history'
locked = json.loads((history/'plan.lock.json').read_text(encoding='utf-8'))['sha256']
sha = {Path(name).name: value for name, value in locked.items()}
for name in ('10_protocol.md','01_plan.md','freeze.json'):
    assert hashlib.sha256((history/name).read_bytes()).hexdigest() == sha[name]
groups = []
for row in (d/'sets.tsv').read_text().splitlines():
    name, *genes = row.split('\t')
    groups.append((name, set(genes)))
names = [sig for sig, _ in groups]
assert len(names) == len(set(names)) == 50

scores, details, interactions = [], [], []
for c in "PKR":
    q = d / c
    f2 = pd.read_csv(old / c / "signatures.tsv", sep='\t')
    assert list(f2.signature) == names
    genes = {v: (q / (v + ".genes")).read_text().splitlines() for v in 'xy'}
    u2, u3 = [set((q / f'u{k}.txt').read_text().splitlines()) for k in '23']
    assert u3 < u2 and u2 == (set(genes['x']) & set(genes['y'])) - {'0'}
    with np.load(old/c/'scores.npz') as ref, np.load(p.parent/'private'/f'{c}.npz') as now:
        n = now['A1'].shape[0]
        rank = {}
        for state in 'ABCN':
            for side, letter, file in [('1','a','x'), ('2','b','y')]:
                k = state + side
                rows = {'A':len(u2),'B':len(u2),'C':len(u3),'N':len(genes[file])}[state]
                obs = np.fromfile(q / f'{k}.raw', dtype='<f8').reshape(n,50)
                assert np.isfinite(obs).all()
                if state == 'N':
                    expected = ref[letter][0]
                else:
                    expected = now[k]
                    if state != 'A':
                        assert np.array_equal(expected, ref[letter + ('2' if state=='B' else '3')][0])
                ref_order = np.argsort(-expected, axis=0, kind='stable')
                rank[k] = np.argsort(-obs, axis=0, kind='stable')
                ties = np.count_nonzero(np.diff(np.sort(obs,axis=0),axis=0)==0)
                scores.append(dict(project=c, key=k, rows=rows, n=n, comparisons=obs.size,
                                   max_raw_abs_err=np.abs(obs - rows*expected).max(),
                                   rank_mismatches=int(np.sum(rank[k] != ref_order)),
                                   sample_score_ties=ties))
                assert np.abs(obs - rows*expected).max() <= 1e-6 and np.array_equal(rank[k],ref_order)
    for cut in [10,20,50]:
        k = (cut * n + 99)//100
        for i, (signature, members) in enumerate(groups):
            pick = {key:set(order[:k,i]) for key,order in rank.items()}
            shared = {s:pick[s+'1'] & pick[s+'2'] for s in "ABCN"}
            if cut==20:
                # 由四格重叠人数直接计算交互。F2 曲线中 B、C 各自使用共同成员。
                J = {}
                for s in "BC":
                    cross_x = len(pick['N1'] & pick[s+'2'])
                    cross_y = len(pick[s+'1'] & pick['N2'])
                    J[s] = (len(shared[s]) + len(shared['N']) - cross_x - cross_y) / k
                J2, J3, T = J['B'], J['C'], J['C']-J['B']
                np.testing.assert_allclose([J2,J3,T],f2.loc[i,['J2','J3','T']].to_numpy(float),atol=1e-11,rtol=0)
                interactions.append(dict(project=c,signature=signature,k=k,J2_pp=100*J2,J3_pp=100*J3,T_pp=100*T))
            for a,b in ['AB','BC','AC']:
                left, right = shared[a], shared[b]
                was, now = len(left), len(right)
                kept = len(left & right)
                dropped = [len(pick[a+j] - pick[b+j]) for j in '12']
                details.append(dict(project=c,signature=signature,M2=len(members&u2),M3=len(members&u3),n=n,k=k,
                                    cut=cut,path=a+b,old=was,new=now,stable=kept,lost=len(left-right),added=len(right-left),
                                    equal=was==now,hidden=was==now and left != right,retention=kept/was if was else np.nan,
                                    gain=(now-was)*100/k,abs_gain=abs(now-was)*100/k,
                                    turn1=dropped[0]*100/k,turn2=dropped[1]*100/k,turn=sum(dropped)*50/k,
                                    workflow_1_lost=dropped[0],workflow_2_lost=dropped[1],
                                    old_agreement=was*100/k,new_agreement=now*100/k))
df = pd.DataFrame(details)
it = pd.DataFrame(interactions)
ret, means = [], []
for (c, path, cut), v in df.groupby(['project','path','cut'],sort=False):
    assert len(v) == 50
    means.append(dict(project=c,path=path,cut=cut,n=int(v.n.iat[0]),k=int(v.k.iat[0]),
                      signatures=len(v),lost_members=int((v.M2>v.M3).sum()),median_member_loss=(v.M2-v.M3).median(),
                      same_count=int(v.equal.sum()),same_count_changed=int(v.hidden.sum()),
                      zero_old=int((v.old==0).sum()),**v[['turn','turn1','turn2','gain','abs_gain','old_agreement','new_agreement']].mean().to_dict()))
    if cut != 20:
        continue
    for label, subset in [('all',v),('equal',v[v.equal]),('equal_changed',v[v.hidden])]:
        valid = subset[subset.old>0]
        q1, med, q3 = np.percentile(valid.retention,[25,50,75],method='linear') if len(valid) else (np.nan,)*3
        ret.append(dict(project=c,path=path,group=label,total=len(subset),valid=len(valid),excluded=len(subset)-len(valid),
                        q25=q1,median=med,q75=q3))
summary = pd.DataFrame(means)
retention = pd.DataFrame(ret)
checks = []


def compare(df, reference, keys):
    expected = pd.read_csv(p.parent/'results'/f'{reference}.tsv',sep='\t')
    a, b = [t.set_index(keys).sort_index() for t in [df, expected]]
    assert a.index.is_unique and b.index.is_unique and a.index.equals(b.index)
    for col in a.columns.intersection(b.columns):
        raw, std = a[col].astype(float), b[col].astype(float)
        np.testing.assert_allclose(raw, std, rtol=0, atol=1e-10, equal_nan=True)
        checks.append(dict(reference=reference, field=col, rows=len(raw), max_abs_error=(raw-std).abs().max()))


compare(df,'paths',['project','signature','cut','path'])
compare(summary.rename(columns={'same_count':'equal','same_count_changed':'hidden','zero_old':'old_zero'}),'means',['project','cut','path'])
compare(retention,'retention',['project','group','path'])
for basename, table in [('r_scores',pd.DataFrame(scores)),('per_signature',df),('means',summary),
                        ('retention',retention),('F2_interaction',it),('crosschecks',pd.DataFrame(checks))]:
    table.to_csv(out/f'{basename}.tsv',sep='\t',index=False,mode='x',float_format='%.16g')
print(pd.DataFrame(scores).groupby('project').agg({'comparisons':'sum','max_raw_abs_err':'max','rank_mismatches':'sum','sample_score_ties':'sum'}))
print(it.groupby('project')[['J2_pp','J3_pp','T_pp']].mean().round(3))
print(summary[summary.cut==20][['project','path','turn','gain','abs_gain','same_count','same_count_changed']].round(3).to_string(index=False))
print(retention[retention.path=='BC'].round(4).to_string(index=False))
