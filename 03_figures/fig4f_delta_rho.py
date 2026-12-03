# -*- coding: utf-8 -*-
"""
fig4f_delta_rho.py — Figure 4 新增面板 f：同一成纤维代理下「22 基因核心 vs 308 总分」的 Δρ 及区间

数据：证据_分析与核查/修订_20261201_v1/data/R1_delta_rho_bootstrap.tsv
样式：与 fig4_group.py 同字体、同线宽、同配色；单面板高 46 mm，可整段插入组版底部。
输出：fig4f_delta_rho.pdf / .png
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = ("C:/Users/刘宸瑞/Desktop/脂肪因子生信/manuscript/证据_分析与核查/"
     "修订_20261201_v1/data")
FIG = "C:/Users/刘宸瑞/Desktop/脂肪因子生信/manuscript/output/figures"
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 6.4,
    "axes.linewidth": 0.6, "axes.labelsize": 6.0,
    "xtick.labelsize": 5.6, "ytick.labelsize": 5.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.2, "ytick.major.size": 2.2,
    "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
})
C = dict(blue="#2166a5", red="#b8232f", grey="#7f7f7f", ink="#40566b", light="#d9d9d9")
MM = 1 / 25.4

d = pd.read_csv(os.path.join(D, "R1_delta_rho_bootstrap.tsv"), sep="\t")
d["label"] = np.where(d.mcp == "QN", d.algorithm + " (QN)", d.algorithm + " (no QN)")
ORDER = ["ssGSEA (no QN)", "ssGSEA (QN)", "GSVA (no QN)", "GSVA (QN)"]
d = d.set_index("label").loc[ORDER].reset_index()

W, H = 86.0, 46.0
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([0.30, 0.27, 0.66, 0.60])

y = np.arange(len(d))[::-1]
for yi, r in zip(y, d.itertuples()):
    excl0 = (r.ci_low > 0) or (r.ci_high < 0)
    col = C["red"] if r.algorithm == "ssGSEA" else C["grey"]
    ax.plot([r.ci_low, r.ci_high], [yi, yi], color=col, lw=1.4,
            solid_capstyle="butt", alpha=1.0 if excl0 else 0.55, zorder=2)
    ax.plot([r.delta_rho], [yi], "o", ms=3.4, color=col, zorder=3,
            mfc=col if excl0 else "white", mew=1.0)
    ax.annotate(("%.2f" % r.delta_rho) + (" *" if excl0 else ""),
                xy=(r.ci_high + 0.012, yi), va="center", ha="left",
                fontsize=4.8, color=col)

ax.axvline(0, color="#4d4d4d", lw=0.6, ls=(0, (2, 2)), zorder=1)
ax.set_yticks(y)
ax.set_yticklabels(d.label, fontsize=5.2)
ax.set_xlim(-0.14, 0.74)
ax.set_ylim(-1.35, len(d) - 0.4)
ax.set_xlabel(r"$\Delta\rho$ = $\rho$(22-gene core) $-$ $\rho$(308-gene total), vs fibroblast content",
              fontsize=5.4, labelpad=2)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="both", length=1.6, pad=1.2)

ax.annotate("all four CIs exclude 0", xy=(0.42, 0.06), xycoords="axes fraction",
            fontsize=4.8, color=C["ink"], style="italic")
fig.text(0.30, 0.035, "n = 470 samples / 467 patients; patient-level bootstrap, 2000 resamples",
         fontsize=4.4, color=C["grey"], style="italic")

fig.text(0.02, 0.90, "f", fontsize=9.0, fontweight="bold")
fig.text(0.10, 0.90, "Core exceeds total under both algorithms", fontsize=6.8, fontweight="bold")

for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, "fig4f_delta_rho." + ext), dpi=300)
print("OK -> fig4f_delta_rho.pdf / .png")
print(d[["label", "rho_core_fib", "rho_all308_fib", "delta_rho", "ci_low", "ci_high"]]
      .round(4).to_string(index=False))
