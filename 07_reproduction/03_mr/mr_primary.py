#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
B-1 主分析脚本（SAP v1.4 裁定 2026-10-13，用户指令十一）。

口径（锁定）：
  ① 主分析 = **乘性随机效应 IVW**（TwoSampleMR / MendelianRandomization 默认口径）
     se_re = se_fixed * sqrt( max(1, Q/df) )
  ② 固定效应 IVW **仅在 Q p>0.05（同质）时**作为补充报告，否则不报。
  ③ DL tau² 权重随机效应 → 已拆分为独立敏感性脚本 mr_sens_dl.py，本脚本不含。
  ④ 点估计（b）在乘性 RE 与固定效应下相同（乘性 RE 只放宽 SE）。

用法:
  python mr_primary.py <input_tsv> <output_tsv>
若省略参数则用核心面板默认路径。
"""
import sys, os, csv, math
from collections import defaultdict

D = 'C:/Users/刘宸瑞/WorkBuddy/2026-10-07-22-15-36/output/P1-数据核验/data/GCST90475578'
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(D, 'MR_input_core_hg38_v2.tsv')
DST = sys.argv[2] if len(sys.argv) > 2 else os.path.join(D, 'MR_primary_core_v4.tsv')


# ---------- 统计工具（纯 Python，无 numpy） ----------
def ncdf(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def chi2_sf(x, df):
    """P(chi2_df > x)，用正则化上不完全伽马函数 Q(a=df/2, x=x/2)。"""
    if x <= 0:
        return 1.0
    a = df / 2.0
    xx = x / 2.0
    if xx < a + 1.0:
        ap, s, dd = a, 1.0 / a, 1.0 / a
        for _ in range(2000):
            ap += 1.0
            dd *= xx / ap
            s += dd
            if abs(dd) < abs(s) * 1e-15:
                break
        return 1.0 - s * math.exp(-xx + a * math.log(xx) - math.lgamma(a))
    b = xx + 1.0 - a
    c = 1e300
    dd = 1.0 / b
    h = dd
    for i in range(1, 2000):
        an = -i * (i - a)
        b += 2.0
        dd = an * dd + b
        if abs(dd) < 1e-300:
            dd = 1e-300
        c = b + an / c
        if abs(c) < 1e-300:
            c = 1e-300
        dd = 1.0 / dd
        de = dd * c
        h *= de
        if abs(de - 1.0) < 1e-15:
            break
    return math.exp(-xx + a * math.log(xx) - math.lgamma(a)) * h


def norm_ppf(p):
    # Acklam 近似
    if p <= 0 or p >= 1:
        return None
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    dd = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
          3.754408661907416e+00]
    plow, phigh = 0.02425, 1 - 0.02425
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
               ((((dd[0]*q+dd[1])*q+dd[2])*q+dd[3])*q+1)
    if p > phigh:
        q = math.sqrt(-2 * math.log(1 - p))
        return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
                ((((dd[0]*q+dd[1])*q+dd[2])*q+dd[3])*q+1)
    q = p - 0.5
    r = q * q
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / \
           (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1)


# ---------- 读入 ----------
rows = []
with open(SRC, encoding='utf-8') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        try:
            sx = float(r['se_exp']); sy = float(r['se_out'])
            bx = float(r['beta_exp']); by = float(r['beta_out'])
        except Exception:
            continue
        if sx <= 0 or sy <= 0:
            continue
        rows.append(dict(label=r['label'], rsid=r['rsid'], bx=bx, sy=sy,
                         by=by, p_out=r.get('p_out', '')))
by_exp = defaultdict(list)
for r in rows:
    by_exp[r['label']].append(r)


def ivw_multiplicative(d):
    k = len(d)
    w = [1.0 / x['sy'] ** 2 for x in d]
    Swxy = sum(wi * x['bx'] * x['by'] for wi, x in zip(w, d))
    Swxx = sum(wi * x['bx'] ** 2 for wi, x in zip(w, d))
    b = Swxy / Swxx
    se_fixed = math.sqrt(1.0 / Swxx)
    Q = sum(wi * (x['by'] - b * x['bx']) ** 2 for wi, x in zip(w, d))
    df = max(k - 1, 1)
    Qp = chi2_sf(Q, df)
    # ★ 乘性随机效应（主分析）
    c = Q / df if Q > df else 1.0
    se_re = se_fixed * math.sqrt(c)
    return dict(k=k, b=b, se_fixed=se_fixed, se_re=se_re, Q=Q, df=df, Qp=Qp, c=c)


def egger(d):
    k = len(d)
    if k < 3:
        return None
    w = [1.0 / x['sy'] ** 2 for x in d]
    sw = sum(w); swx = sum(wi * x['bx'] for wi, x in zip(w, d))
    swy = sum(wi * x['by'] for wi, x in zip(w, d))
    swxx = sum(wi * x['bx'] ** 2 for wi, x in zip(w, d))
    swxy = sum(wi * x['bx'] * x['by'] for wi, x in zip(w, d))
    den = sw * swxx - swx ** 2
    if den == 0:
        return None
    slope = (sw * swxy - swx * swy) / den
    inter = (swy * swxx - swx * swxy) / den
    resid = [x['by'] - inter - slope * x['bx'] for x in d]
    s2 = sum(wi * r ** 2 for wi, r in zip(w, resid)) / (k - 2)
    se_i = math.sqrt(s2 * swxx / den); se_s = math.sqrt(s2 * sw / den)
    return dict(inter=inter, p_int=2 * (1 - ncdf(abs(inter / se_i))),
                slope=slope, se_slope=se_s, p_slope=2 * (1 - ncdf(abs(slope / se_s))))


order = ['leptin', 'leptin_alt', 'leptin_BMIadj', 'leptin_BMIadj_alt',
         'adiponectin', 'resistin', 'resistin_pQTL',
         'lymphocyte', 'lymphocyte_chen', 'lymphocyte_barton',
         'WBC', 'WBC_chen', 'BMI', 'BMI_loh']

print('=' * 108)
print('B-1 主分析（乘性随机效应 IVW，SAP v1.4）  结局 = GCST90475578 (MVP melanoma)')
print('=' * 108)
print('%-22s %3s %8s %18s %10s %8s %7s %9s' %
      ('exposure', 'k', 'OR', '95% CI', 'p(multRE)', 'Q', 'Qp', 'hetero?'))
print('-' * 108)

out_rows = []
for lbl in order:
    d = by_exp.get(lbl, [])
    if not d:
        continue
    r = ivw_multiplicative(d)
    z = r['b'] / r['se_re']
    p = 2 * (1 - ncdf(abs(z)))
    orv = math.exp(r['b'])
    lo, hi = math.exp(r['b'] - 1.96 * r['se_re']), math.exp(r['b'] + 1.96 * r['se_re'])
    hetero = r['Qp'] < 0.05
    eg = egger(d)
    # 固定效应当且仅当同质时补充
    rep_fixed = 'YES' if r['Qp'] > 0.05 else 'NO'
    zf = r['b'] / r['se_fixed']
    pf = 2 * (1 - ncdf(abs(zf)))
    print('%-22s %3d %8.3f (%6.3f-%6.3f) %10.4f %8.2f %7.4f %9s' %
          (lbl, r['k'], orv, lo, hi, p, r['Q'], r['Qp'], 'YES' if hetero else 'no'))
    if r['k'] < 3:
        print('%-22s      ⚠ 工具数 %d < 3，无法做 Egger/异质性稳健性' % ('', r['k']))
    if eg:
        print('%-22s      Egger 截距 %.5f (p=%.4f) | Egger 斜率 OR %.3f (p=%.4f)' %
              ('', eg['inter'], eg['p_int'], math.exp(eg['slope']), eg['p_slope']))
    out_rows.append(dict(
        exposure=lbl, k=r['k'], method='IVW-random(multiplicative)',
        OR=orv, lo=lo, hi=hi, beta=r['b'], se=r['se_re'], p=p,
        Q=r['Q'], Q_df=r['df'], Q_p=r['Qp'], inflation=math.sqrt(r['c']),
        fixed_OR=math.exp(r['b']), fixed_se=r['se_fixed'], fixed_p=pf,
        fixed_reportable=rep_fixed,
        egger_int=(eg['inter'] if eg else ''), egger_int_p=(eg['p_int'] if eg else ''),
        egger_slope_OR=(math.exp(eg['slope']) if eg else ''),
        egger_slope_p=(eg['p_slope'] if eg else '')))

hdr = ['exposure', 'k', 'method', 'OR', 'OR_lo', 'OR_hi', 'beta', 'se', 'p',
       'Q', 'Q_df', 'Q_p', 'se_inflation_sqrt', 'fixed_OR', 'fixed_se', 'fixed_p',
       'fixed_reportable(Qp>0.05)', 'egger_intercept', 'egger_intercept_p',
       'egger_slope_OR', 'egger_slope_p']
with open(DST, 'w', encoding='utf-8', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(hdr)
    for o in out_rows:
        w.writerow([o['exposure'], o['k'], o['method'],
                    f'{o["OR"]:.4f}', f'{o["lo"]:.4f}', f'{o["hi"]:.4f}',
                    f'{o["beta"]:.5f}', f'{o["se"]:.5f}', f'{o["p"]:.5g}',
                    f'{o["Q"]:.4f}', o['Q_df'], f'{o["Q_p"]:.4g}', f'{o["inflation"]:.4f}',
                    f'{o["fixed_OR"]:.4f}', f'{o["fixed_se"]:.5f}', f'{o["fixed_p"]:.5g}',
                    o['fixed_reportable'],
                    (f'{o["egger_int"]:.5f}' if o['egger_int'] != '' else ''),
                    (f'{o["egger_int_p"]:.4f}' if o['egger_int_p'] != '' else ''),
                    (f'{o["egger_slope_OR"]:.4f}' if o['egger_slope_OR'] != '' else ''),
                    (f'{o["egger_slope_p"]:.4f}' if o['egger_slope_p'] != '' else '')])
print()
print('→', DST)
print('提示：fixed_* 列仅当 fixed_reportable(Qp>0.05)=YES 时允许引用。')
