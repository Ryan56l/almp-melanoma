"""独立核算补充数据及其与原始交互量的关系。"""
from pathlib import Path
import argparse,numpy as np,pandas as pd
p=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument('--recomputed',action='store_true')
args=ap.parse_args()
agg=p/'aggregate'
r=p if args.recomputed else agg
def get(n,b=r):return pd.read_csv(b/(n+'.tsv'),sep='\t',float_precision='round_trip')
def eq(x,y):np.testing.assert_allclose(x,y,rtol=1e-9,atol=1e-9)
t=get('results/paths')
assert len(t)==1350 and not t.duplicated(['project','cut','path','signature']).any()
assert ((t.old==t.new)&(t.stable<t.old)).equals(t.hidden)
eq(t.lost,t.old-t.stable);eq(t.added,t.new-t.stable)
eq(t.retention,t.stable/t.old);eq(t.gain,(t.new-t.old)*100/t.k);eq(t.turn,(t.turn1+t.turn2)/2)
pr=get('f2/summary_pp').set_index('study')
assert list(pr.index)==list('PKR')
for c in 'PKR':
    z=get('f2/'+c+'/signatures')
    for key in '23':
        eq(z['J'+key],z['D10'+key]+z['D01'+key]-z['D00'+key]-z['D11'+key])
    eq(z['T'],z.J3-z.J2);eq(z['T'].mean()*100,pr.loc[c,'T'])
    u=t[(t.project==c)&(t.cut==20)].set_index(['path','signature'])
    a,b,d=[u.loc[key].loc[z.signature] for key in ['AB','BC','AC']]
    eq(b.turn,(z.turnover_A+z.turnover_B)*50);eq(b.gain,100*z.change_H)
    eq(d.gain,a.gain+b.gain)
    assert (d.turn<=a.turn+b.turn+1e-9).all()
    eq(pr.loc[c,'L'],pr.loc[c,'F1']-pr.loc[c,'F0'])
    co=get('f2/decomposition_pp')
    co=co[(co.study==c)&(co.metric=='J')].iloc[0]
    m=get('f2/'+c+'/masks')
    for typ in ['matched','uniform']:
        x=m[m['mask']==typ].J*100-pr.loc[c,'J2']
        assert len(x)==199
        eq(x.mean(),co[typ+'_mean']);eq(x.quantile([.025,.975]),[co[typ+'_low'],co[typ+'_high']])
    eq(co.change,co.quantity+co.matched_shift+co.residual)
    print(c,'T, step-specific turnover and equal-size control summaries verified.')
if args.recomputed:
    for f in sorted((agg/'results').glob('*.tsv')):
        x=f.relative_to(agg).with_suffix('').as_posix()
        pd.testing.assert_frame_equal(get(x),get(x,agg),check_dtype=False,rtol=1e-9,atol=1e-9)
    print('All four post hoc tables agree.')
print('Checked',len(t),'project, state, fraction and signature combinations.')
