# -*- coding: utf-8 -*-
"""
pathology_pairing_inventory.py — TCGA-SKCM「病理切片 × RNA」配对可行性清单

只查询 GDC 元数据（不下载任何 .svs），统计三个层级：
  L1 同一组织份（sample barcode 前 15 位一致）
  L2 仅同一患者（前 12 位一致）
  L3 无法配对
同时按 data_type / experimental_strategy 汇总，避免把「文件数」误当「病例数」。

输出：pathology_pairing_inventory_v1.tsv / .md
"""
import json
import os
import urllib.request
import pandas as pd

API = "https://api.gdc.cancer.gov/files"
OUT = os.path.dirname(os.path.abspath(__file__))
FIELDS = ",".join([
    "file_id", "file_name", "data_type", "experimental_strategy",
    "cases.submitter_id", "cases.samples.submitter_id", "cases.samples.sample_type",
])


def fetch(filters, page=2000):
    rows, frm = [], 0
    while True:
        payload = {"filters": filters, "fields": FIELDS, "format": "JSON",
                   "size": page, "from": frm}
        req = urllib.request.Request(API, data=json.dumps(payload).encode(),
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=120) as r:
            hits = json.load(r)["data"]["hits"]
        if not hits:
            break
        rows.extend(hits)
        frm += page
        if len(hits) < page:
            break
    return rows


def flatten(rows):
    out = []
    for h in rows:
        cases = h.get("cases") or []
        for c in cases:
            cid = c.get("submitter_id")
            for s in (c.get("samples") or []):
                out.append(dict(file_id=h["file_id"], file_name=h.get("file_name"),
                                data_type=h.get("data_type"),
                                strategy=h.get("experimental_strategy"),
                                case=cid, sample=s.get("submitter_id"),
                                sample_type=s.get("sample_type")))
    return pd.DataFrame(out)


def main():
    slide_f = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-SKCM"]}},
        {"op": "in", "content": {"field": "data_type", "value": ["Slide Image"]}}]}
    rna_f = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-SKCM"]}},
        {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}}]}

    slides = flatten(fetch(slide_f))
    rna = flatten(fetch(rna_f))
    print("slide rows", len(slides), "rna rows", len(rna), flush=True)

    slides["sb15"] = slides["sample"].astype(str).str[:15]
    slides["pt12"] = slides["case"].astype(str).str[:12]
    rna["sb15"] = rna["sample"].astype(str).str[:15]
    rna["pt12"] = rna["case"].astype(str).str[:12]

    l1 = set(slides.sb15) & set(rna.sb15)
    slide_pts = set(slides.pt12)
    rna_pts = set(rna.pt12)
    l2_only = (slide_pts & rna_pts) - {p for p in slide_pts
                                       if any(p == q for q in
                                              {s[:12] for s in l1})}

    summ = pd.DataFrame([
        dict(level="slides_files", n=len(slides)),
        dict(level="slides_unique_cases", n=slides.pt12.nunique()),
        dict(level="slides_unique_samples", n=slides.sb15.nunique()),
        dict(level="rna_files", n=len(rna)),
        dict(level="rna_unique_cases", n=rna.pt12.nunique()),
        dict(level="rna_unique_samples", n=rna.sb15.nunique()),
        dict(level="L1_same_sample_both", n=len(l1)),
        dict(level="L1_cases", n=len({s[:12] for s in l1})),
        dict(level="L2_patient_only_no_same_sample", n=len(l2_only)),
        dict(level="L3_slide_cases_without_rna", n=len(slide_pts - rna_pts)),
    ])
    summ.to_csv(os.path.join(OUT, "pathology_pairing_inventory_v1.tsv"),
                sep="\t", index=False)
    print(summ.to_string(index=False), flush=True)

    md = ["# TCGA-SKCM 病理切片 × RNA 配对可行性清单", "",
          "> 仅元数据统计，未下载任何切片。层级定义：L1 同一组织份；L2 仅同一患者；L3 无配对。", "",
          "| 指标 | 数量 |", "|---|---:|"]
    md += [f"| {r.level} | {r.n} |" for r in summ.itertuples()]
    md += ["", "## 判读要点", "",
           "- 文件数 ≠ 病例数：同一病例可有多张切片或多条 RNA 文件。",
           "- L1 才是「同一组织份」的强配对；L2 只能做患者层级关联，不能当同病灶验证。",
           "- 即便 L1 成立，切片定量测的是组织构成，不等于成纤维细胞来源，也不等于脂质代谢活性。"]
    open(os.path.join(OUT, "pathology_pairing_inventory_v1.md"), "w",
         encoding="utf-8").write("\n".join(md))
    print("saved inventory")


if __name__ == "__main__":
    main()
