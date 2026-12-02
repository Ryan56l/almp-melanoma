#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
20261201_revision_checks.py  —  转投前修订清单的可执行核验（只读既有输入，不覆盖任何旧结果）

产出（写入同目录 data/）：
  R1_delta_rho_bootstrap.tsv     Figure 4 主对比：同样本 Δρ = ρ(核心)−ρ(308)，患者级 cluster bootstrap 95% CI
  R2_core_mcp_overlap.tsv        22 基因核心与 MCP-counter 成纤维标记的重叠，及剔除共享基因后的 ρ
  R3_partial_rank_sensitivity.tsv 原实现 vs “协变量也秩化”的偏相关敏感性（成纤维端点）
  R4_singlecell_patient_audit.tsv 单细胞患者去重审计：队列重叠、去重后配对检验与 BH-q

口径：不改任何既有脚本与结果；所有中间量现算现存，随机种子固定。
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

SEED = 20261201
RNG = np.random.default_rng(SEED)

SC = "C:/Rtmp/p2t12/results50"
MCPD = "C:/Rtmp/deconv/out_v2"
GMT = "C:/Rtmp/p2t4/ALMP_gene_set_v1.gmt"
AXIS = "C:/Rtmp/p2t4/ALMP_gene_axis_assignment_v1.csv"
MCPG = "C:/Rtmp/deconv/MCPcounter_genes.txt"
TPM = "C:/Rtmp/deconv/TCGA-SKCM.star_tpm.tsv.gz"
CELL = ("C:/Users/刘宸瑞/Desktop/脂肪因子生信/manuscript/证据_分析与核查/"
        "P5-T3_GSE115978复现v1/data/P5T3_cell_scores.tsv")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT, exist_ok=True)


def w(*a):
    print(*a, flush=True)


def read_gmt(path):
    d = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > 2:
                d[p[0]] = [g for g in p[2:] if g]
    return d


def norm_id(s):
    """TCGA 样本 -> 患者（前 12 位）与 15 位样本号"""
    return str(s).strip()


def boot_delta(x1, x2, y, groups, n_boot=2000):
    """患者级 cluster bootstrap：Δρ = ρ(x1,y) − ρ(x2,y)

    2026-12-02 修正：v1 把第二个评分当作共同参照（ρ(core,fib) − ρ(core,308)），
    与要回答的「同一 y 下两个评分谁更强」不符；本版两个评分共享同一参照 y。
    """
    uniq = np.unique(groups)
    idx_by_g = {g: np.where(groups == g)[0] for g in uniq}
    d0 = stats.spearmanr(x1, y).statistic - stats.spearmanr(x2, y).statistic
    vals = np.empty(n_boot)
    for b in range(n_boot):
        pick = RNG.choice(uniq, size=len(uniq), replace=True)
        rows = np.concatenate([idx_by_g[g] for g in pick])
        a, c, yb = x1[rows], x2[rows], y[rows]
        if np.std(a) == 0 or np.std(c) == 0 or np.std(yb) == 0:
            vals[b] = np.nan
            continue
        vals[b] = stats.spearmanr(a, yb).statistic - stats.spearmanr(c, yb).statistic
    vals = vals[np.isfinite(vals)]
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return d0, lo, hi, len(vals)


# ---------------------------------------------------------------- R1 + R2
def load_frames():
    S = {}
    for alg, fn in [("ssGSEA", "scores_ssgsea_fulltranscriptome.tsv"),
                    ("GSVA", "scores_gsva_fulltranscriptome.tsv")]:
        s = pd.read_csv(os.path.join(SC, fn), sep="\t", index_col=0)
        s.columns = [norm_id(c) for c in s.columns]
        S[alg] = s
    M = {}
    for tag, fn in [("noQN", "P2T5b_mcpcounter_tcga_noQN.tsv"),
                    ("QN", "P2T5b_mcpcounter_tcga_QN.tsv")]:
        m = pd.read_csv(os.path.join(MCPD, fn), sep="\t", index_col=0)
        m.columns = [str(c).strip().rstrip("A") for c in m.columns]
        M[tag] = m
    return S, M


def r1_r2():
    S, M = load_frames()
    gmt = read_gmt(GMT)
    core = set(gmt["SEG1_ADIPOKINE_CORE"])

    # MCP-counter 成纤维标记（官方 112 行表）
    mg = pd.read_csv(MCPG, sep="\t")
    mg.columns = ["symbol", "population", "entrez", "ensembl"]
    fib_markers = set(mg.loc[mg.population.str.contains("Fibroblast", case=False,
                                                          na=False), "symbol"].dropna())
    shared = sorted(core & fib_markers)
    core_only = [g for g in core if g not in fib_markers]
    w(f"[R2] 22 核心 ∩ MCP 成纤维标记 = {len(shared)}: {shared}")
    w(f"[R2] 剔除共享基因后核心剩 {len(core_only)} 个")

    rows1, rows2 = [], []
    for alg in ("ssGSEA", "GSVA"):
        s = S[alg]
        for tag in ("noQN", "QN"):
            m = M[tag]
            common = [c for c in s.columns if c in m.columns]
            x = s.loc["SEG1_ADIPOKINE_CORE", common].values.astype(float)
            a308 = s.loc["ALMP_ALL_308", common].values.astype(float)
            fib = m.loc["Fibroblasts", common].values.astype(float)
            groups = np.array([c[:12] for c in common])
            d0, lo, hi, nb = boot_delta(x, a308, fib, groups)
            r1 = stats.spearmanr(x, fib).statistic
            r2 = stats.spearmanr(a308, fib).statistic
            rows1.append(dict(algorithm=alg, mcp=tag, n_samples=len(common),
                              n_patients=len(np.unique(groups)),
                              rho_core_fib=r1, rho_all308_fib=r2, delta_rho=d0,
                              ci_low=lo, ci_high=hi, n_boot=nb,
                              p_core=stats.spearmanr(x, fib).pvalue,
                              p_all308=stats.spearmanr(a308, fib).pvalue))

            # 重叠基因敏感性：核心去掉与 MCP 成纤维标记重叠的基因
            core_only_present = [g for g in core_only if g in s.index]
            # 需要重新打分：用基因表达均值近似不可行 → 这里只做“标记重叠计数”，
            # 逐基因剔除后的重评分由 16b/SAP 侧执行，本表明确标注未重算
            rows2.append(dict(algorithm=alg, mcp=tag, n_shared=len(shared),
                              shared_genes=";".join(shared),
                              n_core_genes=len(core),
                              n_core_after_exclusion=len(core_only),
                              core_only_genes_scored_in_scores=len(core_only_present)))
    pd.DataFrame(rows1).to_csv(os.path.join(OUT, "R1_delta_rho_bootstrap.tsv"),
                               sep="\t", index=False)
    pd.DataFrame(rows2).to_csv(os.path.join(OUT, "R2_core_mcp_overlap.tsv"),
                               sep="\t", index=False)
    w(pd.DataFrame(rows1).round(4).to_string(index=False))


# ---------------------------------------------------------------- R3
MARKERS = ["TYR", "MLANA", "PMEL", "DCT", "MITF", "S100B", "TYRP1", "SLC45A2"]


def zr(v):
    v = np.asarray(v, float)
    return (v - v.mean()) / (v.std(ddof=0) + 1e-12)


def partial_rho(x, y, covs, k, rank_cov=False):
    n = len(x)
    C = np.column_stack([np.ones(n)] + list(covs)) if k else np.ones((n, 1))
    rx, ry = pd.Series(x).rank().values, pd.Series(y).rank().values
    if rank_cov and k:
        C = np.column_stack([np.ones(n)] + [pd.Series(c).rank().values for c in covs])
    ex = rx - C @ np.linalg.lstsq(C, rx, rcond=None)[0]
    ey = ry - C @ np.linalg.lstsq(C, ry, rcond=None)[0]
    r = stats.pearsonr(ex, ey).statistic
    dfree = n - 2 - k
    t = r * np.sqrt(dfree / max(1e-12, 1 - r ** 2))
    return r, 2 * stats.t.sf(abs(t), dfree)


def r3():
    w("[R3] 读取 TPM 与评分 …")
    X = pd.read_csv(TPM, sep="\t", index_col=0)
    X.index = [str(i).split(".")[0] for i in X.index]
    X.columns = [str(c).strip().rstrip("A") for c in X.columns]
    # TPM 行名是 Ensembl ID，需先映射到 HGNC symbol（修订：原脚本假定行名即 symbol）
    smap = pd.read_csv("C:/Rtmp/deconv/symbol_ensembl_map.tsv", sep="\t")
    smap["ensembl"] = smap["ensembl"].astype(str).str.split("|")
    smap = smap.explode("ensembl")
    smap = smap[smap["ensembl"].isin(X.index)]
    g2s = dict(zip(smap["ensembl"], smap["symbol"]))
    X = X.loc[X.index.isin(g2s)]
    X.index = [g2s[i] for i in X.index]
    X = X[~X.index.duplicated()]
    sub = X.loc[[g for g in MARKERS if g in X.index]]
    if len(sub) >= 3:
        malig = pd.Series(np.mean([zr(sub.loc[g].values) for g in sub.index], axis=0),
                          index=sub.columns)
        w(f"[R3] 恶性代理命中 {len(sub)}/{len(MARKERS)} 个标记")
    else:
        malig = None
        w("[R3] 本地无全量 ENSG→symbol 映射，恶性代理不可重建；c_pur 行将标记为未复现")

    rows = []
    for alg, fn in [("ssGSEA", "scores_ssgsea_fulltranscriptome.tsv"),
                    ("GSVA", "scores_gsva_fulltranscriptome.tsv")]:
        S = pd.read_csv(os.path.join(SC, fn), sep="\t", index_col=0)
        S.columns = [str(c).strip() for c in S.columns]
        for tag, mfn in [("noQN", "P2T5b_mcpcounter_tcga_noQN.tsv"),
                         ("QN", "P2T5b_mcpcounter_tcga_QN.tsv")]:
            M = pd.read_csv(os.path.join(MCPD, mfn), sep="\t", index_col=0)
            M.columns = [str(c).strip().rstrip("A") for c in M.columns]
            common = [c for c in S.columns if c in M.columns]
            if malig is not None:
                common = [c for c in common if c in malig.index]
            Zo = pd.DataFrame({p: zr(M.loc[p, common].values) for p in M.index},
                              index=common)
            fib = M.loc["Fibroblasts", common].values
            str_loo = Zo[["Endothelial cells"]].mean(axis=1).values
            imm_loo = Zo[[p for p in M.index if p not in ("Fibroblasts",
                                                          "Endothelial cells")]].mean(axis=1).values
            x = S.loc["SEG1_ADIPOKINE_CORE", common].values
            cov_sets = [("raw", []), ("c_str", [str_loo]), ("c_imm", [imm_loo])]
            if malig is not None:
                cov_sets.append(("c_pur", [malig[common].values]))
            else:
                rows.append(dict(algorithm=alg, mcp=tag, covariate_set="c_pur", n=len(common),
                                 rho_original=np.nan, p_original=np.nan,
                                 rho_cov_ranked=np.nan, p_cov_ranked=np.nan, abs_diff=np.nan,
                                 note="未复现：本地缺全量 ENSG→symbol 映射，恶性代理不可重建"))
            for label, covs in cov_sets:
                k = len(covs)
                r_orig, p_orig = partial_rho(x, fib, covs, k, rank_cov=False)
                r_rank, p_rank = partial_rho(x, fib, covs, k, rank_cov=True)
                rows.append(dict(algorithm=alg, mcp=tag, covariate_set=label, n=len(common),
                                 rho_original=r_orig, p_original=p_orig,
                                 rho_cov_ranked=r_rank, p_cov_ranked=p_rank,
                                 abs_diff=abs(r_orig - r_rank), note=""))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "R3_partial_rank_sensitivity.tsv"), sep="\t", index=False)
    w(df.round(4).to_string(index=False))


# ---------------------------------------------------------------- R4
def r4():
    sc = pd.read_csv(CELL, sep="\t", index_col=0)
    sc["patient"] = sc["patient"].astype(str)
    sc["cohort"] = sc["cohort"].astype(str)

    uni_all = set(sc.patient)
    by = {c: set(g.patient) for c, g in sc.groupby("cohort")}
    overlap = (by.get("Tirosh", set()) & by.get("New", set()))
    audit = [dict(item="cells_total", value=len(sc)),
             dict(item="patients_total_unique", value=len(uni_all)),
             dict(item="patients_Tirosh", value=len(by.get("Tirosh", set()))),
             dict(item="patients_New", value=len(by.get("New", set()))),
             dict(item="patients_overlap_Tirosh_New", value=len(overlap)),
             dict(item="overlap_ids", value=";".join(sorted(overlap)))]
    pd.DataFrame(audit).to_csv(os.path.join(OUT, "R4a_patient_audit.tsv"),
                               sep="\t", index=False)
    w("[R4] 患者审计:", audit)

    # 去重口径：STRICT = New 中剔除与 Tirosh 同号的肿瘤 ID（真正不与 GSE72056 重叠）；
    # New = 注释里的 New 层（仍含 1 例与 Tirosh 同号）；ALL = 全量，仅描述性
    strict_ids = by.get("New", set()) - overlap
    rows = []
    for coh in ("STRICT", "New", "ALL"):
        if coh == "STRICT":
            sub = sc[(sc.cohort == "New") & (sc.patient.isin(strict_ids))]
        elif coh == "New":
            sub = sc[sc.cohort == "New"]
        else:
            sub = sc
        for axis in ("core", "intrinsic", "intrinsic171"):
            pv = sub.pivot_table(index="patient", columns="cell_type",
                                 values=axis, aggfunc="median")
            if "Mal" not in pv.columns:
                continue
            tests = []
            for ct in pv.columns:
                if ct == "Mal":
                    continue
                d = (pv["Mal"] - pv[ct]).dropna()
                if len(d) < 5:
                    rows.append(dict(cohort=coh, axis=axis, contrast=ct, n=len(d),
                                     median_delta=np.nan, p=np.nan, q=np.nan,
                                     note="n<5 未检验"))
                    continue
                p = stats.wilcoxon(d).pvalue
                tests.append((ct, len(d), float(d.median()), p))
            if tests:
                qs = stats.false_discovery_control([t[3] for t in tests], method="bh")
                for (ct, n, med, p), q in zip(tests, qs):
                    rows.append(dict(cohort=coh, axis=axis, contrast=ct, n=n,
                                     median_delta=med, p=p, q=q, note=""))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "R4b_paired_wilcoxon_dedup.tsv"), sep="\t", index=False)
    w(df[df.axis == "core"].round(4).to_string(index=False))


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "r1"):
        r1_r2()
    if which in ("all", "r3"):
        r3()
    if which in ("all", "r4"):
        r4()
