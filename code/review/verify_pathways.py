"""离线核对许可范围内本地持有的五张通路缓存、模块并集和冻结输入。只返回汇总。"""
from pathlib import Path
import csv, json, sys, re
cache,inputs=map(Path,sys.argv[1:])
def read(name):return json.loads((cache/name).read_text(encoding='utf8'))
def require(ok,msg):
    if not ok:raise ValueError(msg)
ids='M00082 M00083 M00085 M00086 M00087 M00415 M00861 M00873'.split()
mods=[read('mod_'+k+'.json') for k in ids]
union=set().union(*mods)
require(len(union)==39 and union==set(read('ko_union.json')),'KO union')
require(all(re.fullmatch('K[0-9]{5}',n) for n in union),'KO format')
order=['hsa00071','hsa04979','hsa00600','hsa00564','hsa01212']
data={k:read('pw_'+k+'.json' if k!='hsa01212' else k+'_genes.json') for k in order}
require([len(v) for v in data.values()]==[43,52,55,104,25],'per-pathway counts')
with (inputs/'ALMP_pathway_membership_v1.csv').open(encoding='utf-8-sig',newline='') as h:
    tab=list(csv.DictReader(h))
pairs={(k,g) for k,genes in data.items() for g in genes}
require(len(tab)==len(pairs)==279 and pairs=={(r['pathway_id'],r['gene_symbol']) for r in tab},'membership pairs')
pathway={g for k,g in pairs}
require(len(pathway)==262,'union size')
rows=[t.split('\t')[2:] for t in (inputs/'ALMP_gene_set_v1.gmt').read_text(encoding='utf8').splitlines()]
seg=read('seg13.json')
require(seg['seg1']==rows[0] and seg['seg3']==rows[2] and list(map(len,(rows[0],rows[2])))==[22,39],'core / effectors')
require(rows[1]==sorted(pathway),'pathway row order')
whole=list(dict.fromkeys(rows[0]+sum(data.values(),[])+rows[2]))
require(whole==rows[5] and len(whole)==308,'combined list order')
print('PASS: 8 modules, 39 KO IDs, 25 mapped genes, 279 pairs, 262 pathway genes, 308 programme genes.')
print('No historical KO-to-gene service responses are inferred from these checks.')
