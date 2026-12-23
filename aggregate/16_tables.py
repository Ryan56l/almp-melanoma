"""整理补充数据，统一百分比与百分点，逐列逐格回读复核。"""
import numpy as np,pandas as pd,openpyxl as xl,sys,math
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.page import PageMargins
from pathlib import Path
P=Path(__file__).resolve().parent
def load(n):return pd.read_csv(P/(n+'.tsv'),sep='\t')
def scale(d,skip):
    d=d.copy()
    for i in d.columns:
        if i not in skip:d[i]=100*d[i]
    return d
def tab(n):return load('f2/'+n)
def pair(n):return pd.concat([tab(c+'/'+n).assign(project=c) for c in 'PKR'],ignore_index=True)
reg={}
def add(n,desc,f):
    assert not f.columns.duplicated().any()
    reg[n]=(desc,f)
add('Projects','P, K, R indicate pancreas, kidney and colorectum. A and B in this sheet denote workflows 1 and 2. A_to_B and B_to_A count nearest matches. Median_pair is cosine similarity. All other counts are integers.',tab('quality_all'))
add('Primary','J2 and J3 compare two restriction choices against native lists. T = J3 minus J2. Adjusted limits apply to T only. Turnover columns are percentages. Other contrasts are percentage points (pp). F0, F1 and L are post hoc.',tab('summary_pp'))
t=tab('intervals_all')
add('F2_estimates','Estimates by project. D and turnover are percentages. Other effects are pp. lo/hi are nominal 95% limits. adjlo/adjhi apply to T only. Dabc denotes restrictions a and b for pool c. The last digit in G and joint identifies the pool.',scale(t,['study','metric']))
s=pair('signatures')
fields=['project','signature']+[v+u for u in '23' for v in 'D00 D10 D01 D11 G0 G1 J joint'.split()]+['T','change_H','turnover_A','turnover_B']
add('F2_signatures','For each of 50 signatures within each project, D and turnover are percentages, other effects pp. joint is the gain comparing both restricted to both native. change_H is the change in joint.',scale(s[fields],fields[:2]))
add('Direct_update','Starting with two pairwise lists. D is disagreement (%), G changes are labelled F0 and F1, and L = F1 minus F0 (pp). Nominal intervals. Reverse0 and reverse1 exchange the roles of the workflows.',scale(tab('direct_all'),['study','metric']))
v=tab('sensitivity_all')[['study','method','k','J2','J3','T','change_H','turnover_A','turnover_B']]
add('Sensitivity','Effects in pp, turnover in %. Wide uses GPL570, midrank assigns mean positions to ties, reverse reverses case tie order, mean uses fixed-member expression. k is quota.',scale(v,['study','method','k']))
add('Stability','Positive, negative and neutral are counts of signatures by T direction. Leave-one-out and 80% subsample summaries in pp, subset_n is the number sampled without replacement. 1,000 subsamples.',scale(tab('stability_all'),['study','positive','negative','neutral','subset_n']))
add('Subsets','Effects in pp. Cross terms reconcile T with L. Same and opposite count case–signature movements in the direct update. Fingerprint requires mutual nearest matches. Histology is the project-typical subset.',scale(tab('subgroups_all'),['study','group','n','same','opposite']))
add('Controls','All effects in pp. Base and actual are levels. Uniform and matched summaries are changes from base, with empirical 2.5th and 97.5th percentiles. Quantity is the uniform mean. Composition is observed minus uniform. Residual is observed minus matched. Counts refer to 199 draws.',tab('decomposition_pp'))
m=pair('masks')[['project','mask','index','mean_rank','nonzero','J']]
m['mask']=m['mask'].replace({'true':'observed'})
m['J_pp']=100*m.pop('J')
m['T_pp']=m.J_pp-m.project.map(tab('summary_pp').set_index('study').J2)
add('Inventory_draws','0 denotes observed. 1–199 are uniform and 200–398 stratified. Mean rank and nonzero frequency are fractions. J and T in pp. Rows are sampled inventories, not independent patients.',m)
add('Wider_comparison','Post hoc equal-size comparison, 199 draws. delta_J and gain are GPL570 minus shortened GPL10558 for interaction and agreement, respectively (pp). Turnover is a percentage. Limits are across inventory draws.',tab('geo_equal_pp_all'))
add('Wider_pools','Additional fixed membership across GPL96, GPL570 and GPL10558. Study_genes counts the external GPL10558 identifiers for the extension. U3 is the restricted size for the platform shown. Effects in pp and turnover in %.',tab('geo_raw_pp_all'))
q=load('results/paths')
a=q.query('path=="AB" and cut==20')[['project','signature','M2','M3']].merge(pair('coverage'),on=['project','signature'],validate='one_to_one')
assert (a.M3==a.retained).all()
a['lost_members']=a.M2-a.M3
add('Membership','M2 is the original set intersected with U2. M3 uses U3. Original is the full set size. Coverage is the retained fraction of original members. Lost_members equals M2 minus M3.',a.drop(columns='retained'))
total=load('results/means')
# 每套签名两条流程均选 k 个病例，计数单位为席位。
total['slots']=2*50*total.k
total['replaced_slots']=np.rint(total['turn']*total.slots/100).astype(int)
assert np.allclose(total.replaced_slots*100/total.slots,total.turn)
add('Path_summary','Cut is top fraction in percent. Turn, turn1 and turn2 are percentages. Gain and abs_gain in pp. Equal counts include unchanged lists. Hidden indicates equal counts with different shared cases. Ties count boundaries across all six scoring conditions. Slots count 2 workflows × 50 sets × k, with repeated cases allowed.',total)
add('Retention','At 20%, retention is stable/old. Fractions with linear quartiles. All, equal and equal_changed are different denominators. Old = 0 is excluded from ratios. Valid indicates the number used.',load('results/retention'))
add('Path_detail','Rows by quota, signature and state change. Old and new are overlap counts. Stable counts retained shared cases. Lost = old minus stable. Added = new minus stable. Hidden requires old = new and stable < old. Retention is a fraction, blank if old = 0. Gain and abs_gain in pp. Turn in %.',q)
b=load('results/intervals')
b['outside_range']=(b.estimate<b.lo95)|(b.estimate>b.hi95)
assert b.outside_range.sum()==6
add('Path_resampling','Post hoc central 95% ranges over 5,000 draws. BC_minus_AB compares turnover in pp. Six absolute changes are below the lower quantile, so these ranges are diagnostics only. Turnover in %, changes in pp.',b)
add('Input_checks','Alternate reconstruction of all paired observations. Identical_expression_values counts exact matches. Distinct M2 genes outside W justify avoiding a second restriction of A.',load('check/input_audit_r1'))
add('GSVA','All native, A, B and C scores, including both workflows. Raw errors refer to the unscaled GSVA output. The numeric suffix identifies workflow. The numerical comparison has no biological accuracy interpretation.',load('check/summary_r1/r_scores'))
add('Draw_checks','Independent re-ranking of expanded copies. Turnover is a percentage. Signed differences are in percentage points. Numerical discrepancies given in pp. Adjusted endpoints only for T. Outside marks estimates outside the resampling range.',load('check/resampling_r1/pairs'))
head=[('Design','F2 uses fixed members and native baselines. Path analyses are post hoc. Each project has 50 signatures. Results use equal signature weights. Cases are paired within projects.'),('States','A = U2 plus M2. B = U2 plus M3. C = U3 plus M3. U2 is the pairwise intersection. U3 also intersects GPL96. M2 and M3 are the available members. AB, BC and AC denote direct comparisons.'),('Reading values','Turnover uses a workflow list of size k. Retention uses the original shared count. A change in agreement is reported in percentage points. Signed gains add. Do not add turnover. Empty cells are undefined or inapplicable.'),('Files','S1 Code contains the tables used for plotting, original numeric scales and scripts. S1 Appendix defines contrasts and controls. The following entries describe this workbook.')]
index=pd.DataFrame(head+[(k,v[0]) for k,v in reg.items()],columns=['Sheet or guide','Definition and units'])
book=xl.Workbook()
book.properties.creator=''
for idx,(title,data) in enumerate([('Guide',index)]+[(k,v[1]) for k,v in reg.items()]):
    sheet=book.active if idx==0 else book.create_sheet()
    sheet.title=title;sheet.sheet_view.showGridLines=False;sheet.sheet_view.zoomScale=85
    sheet.freeze_panes='B2' if idx==0 else 'C2'
    sheet.sheet_properties.pageSetUpPr.fitToPage=True
    sheet.page_setup.orientation='landscape';sheet.page_setup.paperSize=sheet.PAPERSIZE_A3
    sheet.page_setup.fitToWidth=1;sheet.page_setup.fitToHeight=0
    sheet.page_margins=PageMargins(left=.22,right=.22,top=.4,bottom=.44,header=.14,footer=.2)
    sheet.print_title_rows='1:1';sheet.oddFooter.center.text=title+'   |   &P / &N'
    sheet.sheet_properties.tabColor=['143047','127370','B4512D','435E77'][0 if idx==0 else 1 if idx<13 else 2 if idx<18 else 3]
    for j,k in enumerate(data.columns,1):
        col=sheet.column_dimensions[get_column_letter(j)]
        w=max([len(str(k))+3]+[min(44,len(v)+3) for v in data[k] if isinstance(v,str)])
        col.width=([24,108][j-1] if idx==0 else max(13,w))
    sheet.row_dimensions[1].height=29
    for i,row in enumerate([list(data.columns),*data.itertuples(index=False,name=None)],1):
        if idx==0 and i>1:sheet.row_dimensions[i].height=70
        for j,v in enumerate(row,1):
            v=None if pd.isna(v) else v
            if isinstance(v,np.generic):v=v.item()
            cell=sheet.cell(i,j,v)
            warn=i>1 and ((title=='Path_resampling' and row[-1]) or (title=='Path_detail' and row[data.columns.get_loc('hidden')]))
            cell.font=Font(name='Calibri',size=11 if idx==0 else 10,bold=(i==1 or (j==1 and idx==0)),color='FFFFFF' if i==1 else '21374A')
            color='183850' if i==1 else 'FBE6D7' if warn else 'E9F3F5' if i%2==0 else 'FFFFFF'
            cell.fill=PatternFill('solid',fgColor=color)
            cell.alignment=Alignment(vertical='center',horizontal='left' if isinstance(v,str) else 'right',wrap_text=(idx==0 or i==1))
            if isinstance(v,float):cell.number_format='0.00E+00' if abs(v)<1e-7 and v!=0 else '0.0000'
    if idx:sheet.auto_filter.ref=sheet.dimensions
path=P/sys.argv[1]/'S1_Data.xlsx'
with path.open('xb') as f:book.save(f)
b=xl.load_workbook(path,read_only=True)
for name,(_,frame) in reg.items():
    rows=b[name].values
    assert list(next(rows))==list(frame.columns)
    for x,y in zip(rows,frame.itertuples(index=False,name=None),strict=True):
        for a0,b0 in zip(x,y):
            if pd.isna(b0):assert a0 is None
            elif isinstance(b0,str):assert a0==b0
            else:assert math.isclose(a0,b0,abs_tol=1e-18,rel_tol=1e-12)
b.close()
print(len(book.sheetnames),sum(len(f) for _,f in reg.values()),path.stat().st_size)
