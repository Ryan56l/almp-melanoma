# -*- coding: utf-8 -*-
"""双轴最终裁决 v1
规则优先级：
  ① 方案原文点名（方案冻结版点名）优先 —— 方案 v1.3 §六(二) 明列两轴成员
  ② 其余基因用 HPA 客观判据
  ③ 冲突项（方案点名 vs HPA 数据不一致）单列并标注
"""
import json, csv, os

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.path.join(HERE, 'inputs')
OUT = os.path.join(HERE, 'rebuilt')

def num(rec, key):
    if not isinstance(rec, dict): return None
    for k,v in rec.items():
        if key in k:
            try: return float(v)
            except: return None
    return None

NONADIPO_REF = [('skin','skin_1'), ('liver','liver'), ('muscle','skeletal_muscle'),
                ('lymph','lymph_node'), ('esophagus','esophagus')]

def metrics(rec):
    a = num(rec,'adipose')
    refs = {nm: num(rec,k) for nm,k in NONADIPO_REF}
    refs = {k:v for k,v in refs.items() if v is not None}
    if a is None or not refs: return None
    mx = max(refs.values()); mxname = max(refs, key=refs.get)
    ratio = a/mx if mx>0 else (float('inf') if a>0 else 0)
    return {'adipose':a,'max_ref':mx,'max_ref_tissue':mxname,'ratio':ratio,
            'cond_abs': a>=10.0, 'cond_ratio': ratio>=3.0}

# ---- 方案原文点名（预注册，不可事后推翻）----
# v1.1 修改（2026-10-08 裁决②A 落地）：PLIN2/PLIN3/PLIN5 移出组织成分轴，改归内在轴。
#   依据：HPA 实测 PLIN2 肝主导(845.8>脂肪617.1)、PLIN3 食管主导、PLIN5 肝/肌肉主导，
#   与脂肪细胞生物学共识一致（PLIN1/PLIN4 才是脂肪细胞专属标志物）。
#   方案原文"PLIN1–PLIN5 整组归轴"系区间简写造成的事实性笔误，非科学假设 → 附录 A5 登记偏离。
PLAN_TISSUE = ['ADIPOQ','PLIN1','PLIN4','CFD','FABP4']
PLAN_INTRINSIC = ['LEP','LEPR','NAMPT','SERPINE1','CD36','IL6','VEGFA','RARRES2','GPNMB',
                  'PLIN2','PLIN3','PLIN5']   # v1.1 改归
# 改归备注（用于 basis 字段标注，便于溯源）
RECLASSIFIED = {'PLIN2','PLIN3','PLIN5'}

h = json.load(open(os.path.join(IN,'hgnc_check.json'),encoding='utf-8'))
hpa = json.load(open(os.path.join(IN,'hpa_tissue_v2.json'),encoding='utf-8'))
seg = json.load(open(os.path.join(IN,'seg13.json'),encoding='utf-8'))
seg1, seg3 = seg['seg1'], seg['seg3']
seg2=[]
for f in ['pw_hsa00071.json','pw_hsa04979.json','pw_hsa00600.json','pw_hsa00564.json','hsa01212_genes.json']:
    seg2 += json.load(open(os.path.join(IN,f),encoding='utf-8'))

# 段归属
seg_of={}
for g in seg1: seg_of.setdefault(g,set()).add('第一段-脂肪因子核心集')
for g in seg2: seg_of.setdefault(g,set()).add('第二段-脂质通路集')
for g in seg3: seg_of.setdefault(g,set()).add('第三段-执行基因集')

allg=[]
seen=set()
for g in seg1+seg2+seg3:
    if g not in seen: seen.add(g); allg.append(g)

rows=[]; conflicts=[]
for g in allg:
    m = metrics(hpa.get(g,{}))
    plan = '组织成分轴' if g in PLAN_TISSUE else ('肿瘤-免疫内在轴' if g in PLAN_INTRINSIC else None)
    if plan:
        axis = plan
        if g in RECLASSIFIED:
            basis = 'v1.1 改归：HPA 显示脂肪非主导（非脂肪细胞专属），方案区间简写笔误，附录A5 登记偏离'
        else:
            basis = '方案 v1.3 点名单'
        # 冲突检测：方案点名 vs HPA 判据（改归项不再计入冲突）
        if m and g not in RECLASSIFIED:
            if plan=='组织成分轴' and not (m['cond_abs'] and m['cond_ratio']):
                conflicts.append((g,'方案点名组织成分轴，但 HPA 未达双阈值',m))
            if plan=='肿瘤-免疫内在轴' and (m['cond_abs'] and m['cond_ratio']):
                conflicts.append((g,'方案点名内在轴，但 HPA 显示脂肪高度富集',m))
    else:
        if m is None:
            axis='肿瘤-免疫内在轴'; basis='HPA 数据缺失，默认内在轴（保守）'
        elif m['cond_abs'] and m['cond_ratio']:
            axis='组织成分轴'; basis=f"HPA: 脂肪{m['adipose']:.1f} nTPM, 富集比值{m['ratio']:.1f}（≥10 且 ≥3）"
        elif m['cond_abs'] and m['ratio']>=1.0:
            axis='肿瘤-免疫内在轴'; basis=f"HPA: 脂肪{m['adipose']:.1f} nTPM, 富集比值{m['ratio']:.1f}（<3，不足以判定为脂肪专属）"
        else:
            axis='肿瘤-免疫内在轴'; basis=f"HPA: 脂肪{m['adipose']:.1f} nTPM, 富集比值{m['ratio']:.1f}"
    rows.append({
        'gene':g, 'axis':axis, 'basis':basis,
        'segments':';'.join(sorted(seg_of.get(g,[]))),
        'hgnc_id':h.get(g,{}).get('hgnc_id',''),
        'chr':h.get(g,{}).get('location',''),
        'hpa_adipose': f"{m['adipose']:.1f}" if m else '',
        'hpa_max_ref': f"{m['max_ref']:.1f}" if m else '',
        'hpa_max_ref_tissue': m['max_ref_tissue'] if m else '',
        'hpa_ratio': f"{m['ratio']:.2f}" if m else '',
    })

from collections import Counter
print('总数:',len(rows))
print(Counter(r['axis'] for r in rows))
print('\n=== 冲突项（方案点名 vs HPA 数据不一致）%d ===' % len(conflicts))
for g,note,m in conflicts:
    print(f"  {g:10s} {note}  脂肪={m['adipose']:.1f} 比值={m['ratio']:.2f}")


os.makedirs(OUT,exist_ok=True)
with open(os.path.join(OUT,'ALMP_gene_axis_assignment_v1.csv'),'w',newline='',encoding='utf-8-sig') as fh:
    w=csv.DictWriter(fh, fieldnames=['gene','axis','segments','hgnc_id','chr','hpa_adipose','hpa_max_ref','hpa_max_ref_tissue','hpa_ratio','basis'])
    w.writeheader()
    for r in rows: w.writerow(r)
print('\nsaved axis assignment')

# 主表
with open(os.path.join(OUT,'ALMP_gene_set_v1.csv'),'w',newline='',encoding='utf-8-sig') as fh:
    w=csv.DictWriter(fh, fieldnames=['gene_symbol','axis','segments','hgnc_id','chromosome','approved_name'])
    w.writeheader()
    for r in rows:
        w.writerow({'gene_symbol':r['gene'],'axis':r['axis'],'segments':r['segments'],
                    'hgnc_id':r['hgnc_id'],'chromosome':r['chr'],
                    'approved_name':h.get(r['gene'],{}).get('name','')})
print('saved main table')

# GMT
groups={'SEG1_ADIPOKINE_CORE':seg1,'SEG2_LIPID_PATHWAY':sorted(set(seg2)),
        'SEG3_EXECUTOR':seg3,
        'ALMP_COMPOSITIONAL_AXIS':[r['gene'] for r in rows if r['axis']=='组织成分轴'],
        'ALMP_TUMOR_INTRINSIC_AXIS':[r['gene'] for r in rows if r['axis']=='肿瘤-免疫内在轴'],
        'ALMP_ALL_308':allg}
with open(os.path.join(OUT,'ALMP_gene_set_v1.gmt'),'w',encoding='utf-8') as fh:
    for name,gl in groups.items():
        fh.write(name+'\t'+name+'\t'+'\t'.join(gl)+'\n')
print('saved GMT:', {k:len(v) for k,v in groups.items()})
json.dump({'rows':rows,'conflicts':[{'gene':g,'note':n,'adipose':m['adipose'],'ratio':m['ratio']} for g,n,m in conflicts]},
          open(os.path.join(OUT,'axis_final.json'),'w',encoding='utf-8'), ensure_ascii=False, indent=1)
