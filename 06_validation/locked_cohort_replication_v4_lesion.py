# -*- coding: utf-8 -*-
"""
locked_cohort_replication_v4_lesion.py — 病灶级外部队列分析（2026-12-03）

本版统一并明确技术重复的处理层级：
  · 把同一病灶的多张芯片先在**表达层**取均值（log2 强度），得到病灶级表达矩阵；
  · 在病灶级矩阵上再计算 ssGSEA（R/GSVA ssgseaParam, normalize=TRUE）与分位秩分数。
  v3 中 rank 分数在表达层合并、ssGSEA 却在分数层合并，属口径不一致，本版纠正。

输出：
  C:/Rtmp/cohort_mats/<cohort>_lesion_gene_log2.tsv
  C:/Rtmp/cohort_mats/<cohort>_lesion_ssgsea.tsv
  locked_cohort_replication_v4_lesion.tsv
"""
import csv
import gzip
import os
import re
import subprocess
import numpy as np
import pandas as pd
from scipy import stats

DSETS = [
    ("GSE22153", "C:/Users/刘宸瑞/Downloads/GSE22153_series_matrix.txt.gz"),
    ("GSE22154", "C:/Users/刘宸瑞/Downloads/GSE22154_series_matrix.txt.gz"),
]
MATDIR = "C:/Rtmp/cohort_mats"
GMT = "C:/Rtmp/p2t4/ALMP_gene_set_v1.gmt"
MCPG = "C:/Rtmp/deconv/MCPcounter_genes.txt"
OUT = os.path.dirname(os.path.abspath(__file__))
RNG = np.random.default_rng(20261202)  # 与 v3 同一随机种子，便于逐项比对


def read_gmt(path):
    d = {}
    for line in open(path, encoding="utf-8"):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            d[p[0]] = [g for g in p[2:] if g]
    return d


def titles(path):
    g, t = [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                g = [x.strip('"') for x in next(csv.reader([line], delimiter="\t"))[1:]]
            elif line.startswith("!Sample_title"):
                t = [x.strip('"') for x in next(csv.reader([line], delimiter="\t"))[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                break
    return dict(zip(g, t)) if g and t else {}


def boot_delta(x1, x2, y, n=2000):
    idx = np.arange(len(y))
    d0 = stats.spearmanr(x1, y).statistic - stats.spearmanr(x2, y).statistic
    vals = []
    for _ in range(n):
        s = RNG.choice(idx, len(idx), replace=True)
        vals.append(stats.spearmanr(x1[s], y[s]).statistic -
                    stats.spearmanr(x2[s], y[s]).statistic)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return d0, lo, hi


def main():
    gmt = read_gmt(GMT)
    mg = pd.read_csv(MCPG, sep="\t")
    mg.columns = ["symbol", "population", "entrez", "ensembl"]
    fib = sorted(set(mg.loc[mg.population.str.contains("Fibroblast", case=False, na=False),
                           "symbol"].dropna()))

    rows = []
    for name, path in DSETS:
        G = pd.read_csv(os.path.join(MATDIR, f"{name}_gene_log2.tsv"), sep="\t", index_col=0)
        t = titles(path)
        grp = {}
        for c in G.columns:
            grp.setdefault(re.sub(r"_[12]$", "", t.get(c, c)), []).append(c)
        # 关键口径：先在表达层合并，再评分
        L = pd.DataFrame({k: G[v].mean(axis=1) for k, v in grp.items()})
        out = os.path.join(MATDIR, f"{name}_lesion_gene_log2.tsv")
        L.to_csv(out, sep="\t")
        print(f"[{name}] arrays {G.shape[1]} → lesions {L.shape[1]}; 表达层合并后写 {out}", flush=True)

    env = dict(os.environ, TMPDIR="C:/Rtmp/tmp", TEMP="C:/Rtmp/tmp", TMP="C:/Rtmp/tmp")
    os.makedirs("C:/Rtmp/tmp", exist_ok=True)
    subprocess.run(["Rscript", os.path.join(OUT, "ssgsea_lesion.R"), MATDIR, GMT],
                   check=True, timeout=1800, env=env)

    for name, path in DSETS:
        L = pd.read_csv(os.path.join(MATDIR, f"{name}_lesion_gene_log2.tsv"), sep="\t", index_col=0)
        S = pd.read_csv(os.path.join(MATDIR, f"{name}_lesion_ssgsea.tsv"), sep="\t", index_col=0)
        R = L.rank(axis=0, pct=True)
        cg = [g for g in gmt["SEG1_ADIPOKINE_CORE"] if g in R.index]
        ag = [g for g in gmt["ALMP_ALL_308"] if g in R.index]
        fm = [g for g in fib if g in L.index]
        y = L.loc[fm].mean(axis=0)          # MCP-counter 定义：标记表达均值
        for method, c, a in [("rank", R.loc[cg].mean(axis=0), R.loc[ag].mean(axis=0)),
                             ("ssgsea_R", S.loc["SEG1_ADIPOKINE_CORE"], S.loc["ALMP_ALL_308"])]:
            common = [k for k in L.columns if k in y.index]
            d0, lo, hi = boot_delta(c[common].values, a[common].values, y[common].values)
            rows.append(dict(cohort=name, method=method, n_lesions=len(common),
                             core_genes=len(cg), total_genes=len(ag), fib_markers=len(fm),
                             rho_core=stats.spearmanr(c[common], y[common]).statistic,
                             rho_total=stats.spearmanr(a[common], y[common]).statistic,
                             delta=d0, ci_low=lo, ci_high=hi))
            print(f"  [{name}/{method}] n={len(common)} ρc={rows[-1]['rho_core']:+.3f} "
                  f"ρt={rows[-1]['rho_total']:+.3f} Δ={d0:+.3f} [{lo:+.3f},{hi:+.3f}]", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "locked_cohort_replication_v4_lesion.tsv"), sep="\t", index=False)
    print("\n" + df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
