#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
MR 输入表构建 v2 —— SE 从 OR + p 反推。
输出: MR_input_core_hg38.tsv（可直接喂给 IVW）
"""
import os, csv, math

D = 'C:/Users/刘宸瑞/WorkBuddy/2026-10-07-22-15-36/output/P1-数据核验/data/GCST90475578'
exp_p = os.path.join(D, 'tool_snps_meta_hg38_core.tsv')
out_p = os.path.join(D, 'outcome_core_hg38_v2.tsv')
dst = os.path.join(D, 'MR_input_core_hg38_v2.tsv')


def norm_ppf(p):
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
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
               ((((dd[0] * q + dd[1]) * q + dd[2]) * q + dd[3]) * q + 1)
    if p > phigh:
        q = math.sqrt(-2 * math.log(1 - p))
        return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
                ((((dd[0] * q + dd[1]) * q + dd[2]) * q + dd[3]) * q + 1)
    q = p - 0.5
    r = q * q
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / \
           (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)


# ---- 读结局 ----
outcome = {}
with open(out_p, encoding='utf-8') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        k = (r['chromosome'].lstrip('chr'), r['base_pair_location'])
        outcome.setdefault(k, r)
print(f'outcome indexed: {len(outcome)}')

from collections import Counter, defaultdict
stat = Counter()
per = defaultdict(lambda: [0, 0])
rows_out = []

with open(exp_p, encoding='utf-8') as f:
    for e in csv.DictReader(f, delimiter='\t'):
        label = e['label']
        per[label][0] += 1
        hc, hp = e['hg38_chr'], e['hg38_pos']
        if not hc or not hp:
            stat['NO_LIFTOVER'] += 1; continue
        o = outcome.get((hc, hp))
        if o is None:
            stat['NOT_IN_OUTCOME'] += 1; continue

        ea_e, nea_e = e['ea'], e['nea']
        ea_o, nea_o = o['effect_allele'], o['other_allele']
        if {ea_e, nea_e} != {ea_o, nea_o}:
            stat['ALLELE_MISMATCH'] += 1; continue

        try:
            b_exp = float(e['beta']); se_exp = float(e['se'])
            orv = float(o['odds_ratio']); p_out = float(o['p_value'])
        except Exception:
            stat['PARSE_FAIL'] += 1; continue
        if orv <= 0 or not (0 < p_out <= 1):
            stat['BAD_VALUES'] += 1; continue
        z = norm_ppf(1 - p_out / 2)
        if not z:
            stat['NO_Z'] += 1; continue

        flipped = (ea_o != ea_e)
        b_out = math.log(orv) * (-1 if flipped else 1)
        se_out = abs(math.log(orv)) / z

        stat['FLIPPED' if flipped else 'ALIGNED'] += 1
        per[label][1] += 1

        try:
            eaf_o = float(o['effect_allele_frequency'])
            eaf_o_al = (1 - eaf_o) if flipped else eaf_o
        except Exception:
            eaf_o_al = ''

        palin = (ea_e.upper() in 'AT' and nea_e.upper() in 'AT')
        rows_out.append({
            'dataset': e['dataset'], 'label': label, 'rsid': e['rsid'],
            'hg38_chr': hc, 'hg38_pos': hp, 'hg37_chr': e['chr'], 'hg37_pos': e['position'],
            'ea': ea_e, 'nea': nea_e, 'flipped': 'YES' if flipped else 'NO',
            'palindromic': 'YES' if palin else 'NO',
            'beta_exp': b_exp, 'se_exp': se_exp, 'p_exp': e['p'], 'eaf_exp': e['eaf'],
            'beta_out': b_out, 'se_out': se_out, 'or_out': orv, 'p_out': p_out,
            'eaf_out_aligned': eaf_o_al,
            'n_out': o['n'], 'num_cases': o['num_cases'], 'num_controls': o['num_controls'],
            'se_out_source': 'derived_from_OR_and_P',
        })

cols = list(rows_out[0].keys())
with open(dst, 'w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter='\t')
    w.writeheader()
    for r in rows_out:
        w.writerow(r)

print('\n=== match summary ===')
for k, v in stat.most_common():
    print(f'  {k:18s} {v}')
print(f'  USABLE PAIRS     {len(rows_out)}')
print('\n=== by exposure ===')
for k, (t, h) in sorted(per.items()):
    flag = '✅' if h >= 3 else ('⚠️' if h > 0 else '❌')
    print(f'  {flag} {k:22s} {h}/{t}')
print('\n→', dst)
