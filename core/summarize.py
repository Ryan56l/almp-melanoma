"""将主估计、组成参照和临床可解释量按固定定义汇总。数据输出为百分点。"""
import importlib,numpy as np,pandas as pd,sys,hashlib
import pairing as j
P=j.P
read=j.j.tab
def ref(rows,c,key,x0,x3,u,m):
    assert len(u)==len(m)==199
    z=dict(study=c,metric=key,base=x0,actual=x3,change=x3-x0,quantity=u.mean()-x0,composition=x3-u.mean(),matched_shift=m.mean()-u.mean(),residual=x3-m.mean())
    for name,y in [('uniform',u),('matched',m)]:
        lo,hi=np.quantile(y,[.025,.975])
        z.update({name+'_low':lo-x0,name+'_high':hi-x0,name+'_mean':y.mean()-x0,name+'_mcse':y.std(ddof=1)/np.sqrt(len(y)),name+'_below':int((y<x3-1e-8).sum()),name+'_equal':int((abs(y-x3)<=1e-8).sum()),name+'_position':'above' if x3>hi+1e-8 else 'below' if x3<lo-1e-8 else 'inside'})
    assert abs(z['change']-z['quantity']-z['matched_shift']-z['residual'])<1e-9
    rows.append(z)
def run():
    j.guard()
    refdata=[]
    results=[]
    for c in 'PKR':
        d=P/c
        s=read(d/'sensitivity.tsv').set_index('method')
        q=read(d/'quality.tsv').iloc[0]
        t=read(d/'intervals.tsv').set_index('metric')
        assert np.allclose(s.loc['main',t.index].astype(float),t.estimate)
        assert np.allclose(s.loc['mean',['T','turnover_A','turnover_B','J2','J3']].astype(float),0)
        assert np.isclose(s.loc['main','T'],s.loc['reverse','T'])
        r=read(d/'masks.tsv')
        assert len(r.sha256.unique())==399 and r.max_error.max()<1e-12
        assert len(read(d/'signatures.tsv'))==50 and read(d/'coverage.tsv').eligible.all()
        for key in ['J','joint','G0','G1']:
            b=s.loc['main',key+'2']*100
            x=s.loc['main',key+'3']*100
            assert abs(x-r.loc[0,key]*100)<1e-7
            ref(refdata,c,key,b,x,r.loc[r['mask']=='uniform',key]*100,r.loc[r['mask']=='matched',key]*100)
        a=read(d/'direct.tsv').set_index('metric')
        assert np.allclose(a.loc['change_H',['estimate','lo','hi']].astype(float),t.loc['change_H',['estimate','lo','hi']].astype(float))
        def est(tab,key):return 100*tab.loc[key,'estimate']
        results.append(dict(study=c,patients=q.patients,slots=int(s.loc['main','k']),U2=q.u2,U3=q.u3,J2=est(t,'J2'),J3=est(t,'J3'),T=est(t,'T'),T_adjusted_low=100*t.loc['T','adjlo'],T_adjusted_high=100*t.loc['T','adjhi'],G0_change=est(t,'change_G0'),G1_change=est(t,'change_G1'),H_change=est(t,'change_H'),turnover_A=est(t,'turnover_A'),turnover_B=est(t,'turnover_B'),F0=est(a,'F0'),F1=est(a,'F1'),L=est(a,'L'),T_midrank=100*s.loc['midrank','T'],T_wide=100*s.loc['wide','T'],passed=bool(q.qc and est(t,'T')>=5 and t.loc['T','adjlo']>0 and s.loc['midrank','T']>0)))
    for key in ['sensitivity','quality','intervals','direct','gsva','stability','subgroups']:
        if key=='gsva' and not (P/'P'/'gsva.tsv').exists():continue
        tab=pd.concat([read(P/c/(key+'.tsv')) for c in 'PKR'])
        if key=='gsva':assert tab.n.sum()==2700 and tab.above_tol.sum()==0
        j.out(tab,P/(key+'_all.tsv'))
    j.out(pd.DataFrame(results),P/'summary_pp.tsv')
    f=pd.DataFrame(refdata)
    j.out(f,P/'decomposition_pp.tsv')
    print(f.loc[f.metric=='J',['study','change','quantity','composition','matched_shift','residual','uniform_position','matched_position']].round(3).to_string(index=False))
