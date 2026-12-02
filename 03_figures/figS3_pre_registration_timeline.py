# -*- coding: utf-8 -*-
"""
figS3_pre_registration_timeline.py — Figure S3 重绘（2026-12-02）

原 S3 由未归档的一次性脚本生成，图内含旧方法名 "SMR + HEIDI decisive"。
本脚本按 Additional file 1（SAP 台账）的日期与条款重建同一时间线，并把 v1.6 标签
改为 "ratio screen decisive"，与正文及 Figure 1 的表述一致。

数据：投稿包 04_Additional_files/Additional file 1.csv（只读）
输出：figS3_pre_registration_timeline.pdf / .png
"""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LEDGER = ("C:/Users/刘宸瑞/Desktop/脂肪因子生信/投稿包_BMC_Genomics_v1/"
          "04_Additional_files/Additional file 1.csv")
FIG = ("C:/Users/刘宸瑞/Desktop/脂肪因子生信/manuscript/output/figures")

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 6.4,
    "axes.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300,
})

# 图面短标签（台账 clause 为长句，这里只做展示用缩写；v1.6 采用新方法名）
SHORT = {
    "v1.3": "frozen",
    "v1.4": "MR specification",
    "v1.5": "ICB downgrade gate",
    "v1.5.1": "single external cohort",
    "v1.6": "ratio screen decisive",
    "v1.7": "CDS2 demoted",
    "v1.8": "outcome hierarchy",
    "v1.9": "seeded random null",
    "v1.10": "effect scale + MDE",
    "v1.11": "gene universe",
}
COL = {"sealing": "#2166a5", "raising a threshold": "#2E6B3E",
       "correction": "#e08214", "claim withdrawn": "#b8232f"}

d = pd.read_csv(LEDGER)
d = d.sort_values("sequence").reset_index(drop=True)
missing = [v for v in d.version if v not in SHORT]
if missing:
    raise SystemExit("台账出现未定义标签：" + ",".join(missing))

MM = 1 / 25.4
fig = plt.figure(figsize=(180 * MM, 62 * MM))
ax = fig.add_axes([0.06, 0.30, 0.90, 0.34])
ax.set_xlim(-0.4, len(d) - 0.6)
ax.set_ylim(-1, 1)
ax.axis("off")

ax.plot([-0.35, len(d) - 0.65], [0, 0], color="#6f7f8f", lw=1.0, zorder=1)
for i, r in enumerate(d.itertuples()):
    c = COL.get(r.nature.strip(), "#666666")
    up = (i % 2 == 0)
    ax.plot([i], [0], "o", ms=3.2, color=c, zorder=3)
    ax.plot([i, i], [0, 0.28 if up else -0.28], color=c, lw=0.8, zorder=2)
    ax.text(i, (0.36 if up else -0.36), SHORT[r.version], ha="center",
            va="bottom" if up else "top", fontsize=5.2, color="#2f2f2f")
    ax.text(i, (0.70 if up else -0.70), str(r.date), ha="center",
            va="bottom" if up else "top", fontsize=5.6, color=c, fontweight="bold")
    ax.text(i, (0.92 if up else -0.92), r.version, ha="center",
            va="bottom" if up else "top", fontsize=4.8, color="#6f7f8f")

fig.text(0.06, 0.115,
         "green  raising a threshold      blue  sealing      orange  correction "
         "(PP.H4 > 0.8 restored to the frozen value)      red  claim withdrawn",
         fontsize=5.0, color="#3a3a3a")
fig.text(0.06, 0.045,
         "Clauses are drawn in the order sealed; the date is that recorded in the SAP ledger. "
         "The ledger itself, with the clause text and its timing relative to the analysis it governs, "
         "is given in Additional file 1.",
         fontsize=4.8, color="#6b6b6b")

for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, "figS3_pre_registration_timeline." + ext))
print("OK -> figS3_pre_registration_timeline.pdf / .png")
print(d[["sequence", "date", "version", "nature"]].to_string(index=False))
