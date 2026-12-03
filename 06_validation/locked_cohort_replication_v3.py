# -*- coding: utf-8 -*-
"""
locked_cohort_replication_v3.py — 外部队列按与 TCGA 相同的实现重跑（2026-12-02）

相对 v2 的两处实质修正：
  1. 同 symbol 多探针：v2 保留“首次出现”的探针；v3 取**平均表达最高**的探针（与正文声明一致）。
  2. ssGSEA：v2 为自写实现；v3 改为调用 R/GSVA 的 ssgseaParam(normalize=TRUE)，与 TCGA 主分析同一函数。

另：成纤维代理改为 MCP-counter 的定义——标记基因 log2 表达的均值（不做跨样本 z 分数），
使“与 TCGA 同一代理”成立；相关系数为 Spearman，对单调变换稳健。

输出：locked_cohort_replication_v3.tsv、data/cohort_gene_matrices/*.tsv（供 R 使用）
"""
import csv
import gzip
import io
import os
import subprocess
import numpy as np
import pandas as pd
from scipy import stats

DSETS = [
    ("GSE22153", "C:/Users/刘宸瑞/Downloads/GSE22153_series_matrix.txt.gz",
     "C:/Users/刘宸瑞/Downloads/GPL6102.annot.gz"),
    ("GSE22154", "C:/Users/刘宸瑞/Downloads/GSE22154_series_matrix.txt.gz",
     "C:/Users/刘宸瑞/Downloads/GPL6947.annot.gz"),
]
GMT = "C:/Rtmp/p2t4/ALMP_gene_set_v1.gmt"
MCPG = "C:/Rtmp/deconv/MCPcounter_genes.txt"
OUT = os.path.dirname(os.path.abspath(__file__))
MATDIR = "C:/Rtmp/cohort_mats"   # ASCII 路径：R/GSVA 的 HDF5 临时文件不接受中文路径
RNG = np.random.default_rng(20261202)


def read_gmt(path):
    d = {}
    for line in io.open(path, encoding="utf-8"):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            d[p[0]] = [g for g in p[2:] if g]
    return d


def load_matrix(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
        cols = [c.strip('"') for c in f.readline().rstrip("\n").split("\t")[1:]]
        rows, body = [], []
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            p = line.rstrip("\n").split("\t")
            if len(p) != len(cols) + 1:
                continue
            rows.append(p[0].strip('"'))
            body.append([float(x) if x.strip('"') not in ("", "null", "NA") else np.nan
                         for x in p[1:]])
    return np.log2(pd.DataFrame(np.array(body, float), index=rows, columns=cols).clip(lower=0) + 1)


def load_annot(path):
    ann = pd.read_csv(path, sep="\t", skiprows=28, dtype=str, low_memory=False)
    ann.columns = [c.strip() for c in ann.columns]
    m = ann[["ID", "Gene symbol"]].rename(columns={"ID": "probe", "Gene symbol": "symbol"}).dropna()
    return m[m.symbol.str.strip() != ""].drop_duplicates()


def collapse_best(M, mapping):
    """同 symbol 取平均表达最高的探针（v2 的“首次出现”写法在此修正）。"""
    m = mapping[mapping.probe.isin(M.index)]
    sub = M.loc[m.probe.values].copy()
    sub.index = m.symbol.values
    sub["__mean__"] = sub.mean(axis=1)
    sub = sub.sort_values("__mean__", ascending=False)
    sub = sub[~sub.index.duplicated(keep="first")].drop(columns="__mean__")
    return sub


def rank_score(M, genes, alpha=0):
    g = [x for x in genes if x in M.index]
    R = M.rank(axis=0, pct=True)
    return R.loc[g].mean(axis=0), len(g)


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
    os.makedirs(MATDIR, exist_ok=True)
    gmt = read_gmt(GMT)
    keep = ["SEG1_ADIPOKINE_CORE", "SEG2_LIPID_PATHWAY", "SEG3_EXECUTOR",
            "ALMP_COMPOSITIONAL_AXIS", "ALMP_TUMOR_INTRINSIC_AXIS", "ALMP_ALL_308"]
    mg = pd.read_csv(MCPG, sep="\t")
    mg.columns = ["symbol", "population", "entrez", "ensembl"]
    fib = sorted(set(mg.loc[mg.population.str.contains("Fibroblast", case=False, na=False),
                           "symbol"].dropna()))

    rows, prepared = [], []
    for name, path, ann in DSETS:
        M = load_matrix(path)
        Gm = collapse_best(M, load_annot(ann))
        out = os.path.join(MATDIR, f"{name}_gene_log2.tsv")
        Gm.to_csv(out, sep="\t")
        print(f"[{name}] probes {M.shape[0]} × {M.shape[1]} → genes {Gm.shape[0]}", flush=True)
        prepared.append((name, out, Gm))

    # --- R/GSVA ssGSEA（与 TCGA 同一函数、同一默认） ---
    rscript = os.path.join(OUT, "ssgsea_cohorts.R")
    env = dict(os.environ, TMPDIR="C:/Rtmp/tmp", TEMP="C:/Rtmp/tmp", TMP="C:/Rtmp/tmp")
    os.makedirs("C:/Rtmp/tmp", exist_ok=True)
    subprocess.run(["Rscript", rscript, MATDIR, GMT], check=True, timeout=1800, env=env)

    for name, out, Gm in prepared:
        ss = pd.read_csv(os.path.join(MATDIR, f"{name}_ssgsea.tsv"), sep="\t", index_col=0)
        ss.columns = [str(c) for c in ss.columns]
        rk_core, nc = rank_score(Gm, gmt["SEG1_ADIPOKINE_CORE"])
        rk_all, na = rank_score(Gm, gmt["ALMP_ALL_308"])
        fm = [g for g in fib if g in Gm.index]
        f = Gm.loc[fm].mean(axis=0)          # MCP-counter 定义：标记表达均值
        for method, core, total in [
                ("rank", rk_core, rk_all),
                ("ssgsea_R", ss.loc["SEG1_ADIPOKINE_CORE"], ss.loc["ALMP_ALL_308"])]:
            common = [c for c in Gm.columns if c in core.index and c in total.index]
            x1, x2, y = core[common].values, total[common].values, f[common].values
            r1 = stats.spearmanr(x1, y)
            r2 = stats.spearmanr(x2, y)
            d0, lo, hi = boot_delta(x1, x2, y)
            rows.append(dict(cohort=name, method=method, n=len(common),
                             genes=Gm.shape[0], core_found=nc, total_found=na,
                             fib_markers=len(fm),
                             rho_core=r1.statistic, p_core=r1.pvalue,
                             rho_total=r2.statistic, p_total=r2.pvalue,
                             delta=d0, ci_low=lo, ci_high=hi))
            print(f"  [{name}/{method}] ρcore={r1.statistic:+.3f} ρtotal={r2.statistic:+.3f} "
                  f"Δ={d0:+.3f} [{lo:+.3f},{hi:+.3f}]", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "locked_cohort_replication_v3.tsv"), sep="\t", index=False)
    print("\n" + df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
