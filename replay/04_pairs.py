"""独立自助法。对每个重复样本实际展开副本，直接排序、构造布尔成员关系，不调用原加权算法。"""
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run Python without -O. Validation checks are required.")
import pandas as pd
import numpy as np

p = Path(__file__).resolve().parent
old = p.parent / "f2"
private = p.parent / "private" / "gsva_audit" / "raw"
out = p.parent / "gsva_resampling"
out.mkdir()
paths = ["AB", "BC", "AC"]


def choose(scores, k):
    selected = np.zeros(scores.shape, dtype=bool)
    ix = np.argsort(-scores, axis=0, kind='stable')[:k]
    np.put_along_axis(selected, ix, True, axis=0)
    return selected


def summary(sel, k):
    x = [sel[:, :, i, 0] for i in range(3)]
    y = [sel[:, :, i, 1] for i in range(3)]
    shared = np.sum(sel.all(axis=3), axis=0).astype(int)
    z = {}
    for tag, (i, j) in zip(paths, [(0, 1), (1, 2), (0, 2)]):
        change = shared[:, j] - shared[:, i]
        for side, left in enumerate([x, y], start=1):
            z[f'{tag}_turn{side}'] = np.sum(left[i] != left[j]) * 100 / (2 * k * sel.shape[1])
        z[f'{tag}_turn'] = (z[f'{tag}_turn1'] + z[f'{tag}_turn2'])/2
        z[f'{tag}_gain'] = change.mean()*100/k
        z[f'{tag}_abs_gain'] = np.abs(change).mean()*100/k
    z['BC_minus_AB'] = z['BC_turn'] - z['AB_turn']
    return z


def interaction(sel, k):
    # 三个状态依序为 N、B、C。交互量用布尔差乘积直接求出。
    v = sel.astype(np.int8)
    diff_2 = v[:, :, 1] - v[:, :, 0]
    diff_3 = v[:, :, 2] - v[:, :, 0]
    z = {}
    for label, delta in [('J2', diff_2), ('J3', diff_3)]:
        z[label] = np.sum(delta[:, :, 0] * delta[:, :, 1]) * 100 / (k * 50)
    z['T'] = z['J3'] - z['J2']
    return z


def resample(project, array, seed, fn):
    n = array.shape[0]
    k = (n + 4) // 5
    rng = np.random.default_rng(seed)
    theta = fn(choose(array, k), k)
    draws = []
    rows = np.arange(n)
    prob = np.full(n, 1/n)
    for _ in range(5000):
        # 实际展开重复病例，原排序决定同分破并列，副本按出现顺序处理并列。
        repeated = np.repeat(rows, rng.multinomial(n, prob))
        draws.append(fn(choose(array[repeated], k), k))
    df = pd.DataFrame(draws)
    computed = []
    for metric in theta:
        lo, hi, adjlo, adjhi = np.percentile(df[metric], [2.5, 97.5, 5/6, 100-5/6], method='linear')
        computed.append(dict(project=project, metric=metric, estimate=theta[metric], lo95=lo, hi95=hi,
                            boot_mean=df[metric].mean(), outside=not (lo <= theta[metric] <= hi),
                            adjlo=adjlo if metric == "T" else np.nan,
                            adjhi=adjhi if metric == "T" else np.nan))
    return pd.DataFrame(computed), df


frames = []
for i, c in enumerate('PKR'):
    for keys, seed, func in [('ABC', 191101+i, summary), ('NBC', 192601+i, interaction)]:
        values = np.stack([np.fromfile(private / c / f'{a}{b}.raw', dtype='<f8').reshape(-1,50)
                            for a in keys for b in '12'], axis=2).reshape(-1, 50, 3, 2)
        result, draws = resample(c, values, seed, func)
        if keys == 'ABC':
            ref = pd.read_csv(p.parent / "results" / "intervals.tsv", sep='\t')
            ref = ref.loc[ref.project == c].set_index('metric').loc[result.metric]
            fields = ['estimate', 'lo95', 'hi95']
            diff = np.abs(result[fields].values - ref[fields].values)
        else:
            ref = pd.read_csv(old / c / "intervals.tsv", sep='\t').set_index('metric').loc[result.metric]
            diff = np.abs(result[['estimate','lo95','hi95','adjlo','adjhi','boot_mean']].values -
                          ref[['estimate','lo','hi','adjlo','adjhi','bootstrap_mean']].values*100)
            with np.load(old / c / "draws.npz", allow_pickle=False) as f:
                ix = [list(f['names']).index(m) for m in result.metric]
                np.testing.assert_allclose(draws.values, f['draws'][:,ix]*100, atol=1e-10, rtol=0)
        result["max_abs_delta_pp"] = np.nanmax(diff, axis=1)
        assert result.max_abs_delta_pp.max() < 1e-9
        result.to_csv(out / f'{c}_{keys}.tsv', sep='\t', index=False, mode='x')
        print(c, keys, 'max err pp', float(result.max_abs_delta_pp.max()), flush=True)
        frames.append(result)
pd.concat(frames, ignore_index=True).to_csv(out/'pairs.tsv', sep='\t', index=False, mode='x')
