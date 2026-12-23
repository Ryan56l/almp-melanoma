"""按分析记录对病例副本成对重抽。输入为 private 文件夹中三份分值和成员数。"""
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
order=['A1','A2','B1','B2','C1','C2']
pairs=['AB','BC','AC']
def get_counts(w,k,ix,back):
    end=np.take_along_axis(w[ix].cumsum(axis=0),back,axis=0)
    return np.split(np.clip(k-end+w[:,None],0,w[:,None]),6,axis=1)
def intersect(x,y):
    return np.minimum(x,y).sum(axis=0)
def describe(v,k):
    data={}
    for nm,(a,b) in zip('ABC',zip(v[::2],v[1::2])):
        data[nm]=a,b,np.minimum(a,b)
    out={}
    for nm in pairs:
        a,b,z=data[nm[0]]
        x,y,u=data[nm[1]]
        old=z.sum(0)
        new=u.sum(0)
        stable=intersect(z,u)
        turn1=k-intersect(a,x)
        turn2=k-intersect(b,y)
        out[nm]=dict(old=old,new=new,stable=stable,lost=old-stable,added=new-stable,equal=old==new,hidden=(old==new)&(stable<old),
           retention=np.divide(stable,old,out=np.full(old.shape,np.nan),where=old>0),gain=(new-old)*100/k,
           abs_gain=np.abs(new-old)*100/k,turn1=turn1*100/k,turn2=turn2*100/k,turn=(turn1+turn2)*50/k)
    assert np.allclose(out['AB']['gain']+out['BC']['gain'],out['AC']['gain'])
    assert (out['AB']['turn']+out['BC']['turn']>=out['AC']['turn']-1e-8).all()
    return out
def means(v,k):
    zz=describe(v,k)
    q={p+'_'+m:zz[p][m].mean() for p in pairs for m in ['turn','turn1','turn2','gain','abs_gain']}
    q['BC_minus_AB']=q['BC_turn']-q['AB_turn']
    return q
def run(c,seed):
    tab=pd.read_csv(P/'private'/(c+'.tsv'),sep='\t')
    z=np.load(P/'private'/(c+'.npz'))
    sc=np.hstack([z[o] for o in order]);n=len(sc)
    ix=np.argsort(-sc,axis=0,kind='stable')
    back=np.argsort(ix,axis=0)
    desc=[];sums=[]
    for cut in [10,50,20]:
        k=int(np.ceil(n*cut/100))
        v=get_counts(np.ones(n,int),k,ix,back)
        ties=(np.take_along_axis(sc,ix[k-1:k],axis=0)==np.take_along_axis(sc,ix[k:k+1],axis=0)).sum()
        for pair,vals in describe(v,k).items():
            frame=tab.assign(n=n,k=k,cut=cut,path=pair,**vals)
            desc.append(frame)
            sums.append(dict(project=c,cut=cut,k=k,path=pair,ties_all_states=ties,hidden=int(frame.hidden.sum()),equal=int(frame.equal.sum()),old_zero=int((frame.old==0).sum()),**frame[['turn','turn1','turn2','gain','abs_gain']].mean().to_dict()))
    base=means(v,k)
    rng=np.random.default_rng(seed)
    dist=[]
    for i in range(5000):
        w=rng.multinomial(n,np.ones(n)/n)
        sel=get_counts(w,k,ix,back)
        if i<5:
            b=sc[np.repeat(np.arange(n),w)]
            pick=np.argsort(-b,axis=0,kind='stable')[:k]
            alt=np.zeros_like(b,dtype=int)
            np.put_along_axis(alt,pick,1,axis=0)
            assert np.allclose(list(means(np.split(alt,6,axis=1),k).values()),list(means(sel,k).values()))
        dist.append(list(means(sel,k).values()))
    lo,hi=np.quantile(dist,[.025,.975],axis=0)
    bt=pd.DataFrame(dict(project=c,metric=list(base),estimate=list(base.values()),lo95=lo,hi95=hi))
    return pd.concat(desc),pd.DataFrame(sums),bt
if __name__=='__main__':
    out=P/'results'
    out.mkdir()
    allr=[]
    for i,c in enumerate('PKR'):
        x=run(c,191101+i)
        print(x[1].query('cut==20').round(3).to_string(index=False))
        print(x[2].iloc[[0,5,10,15]].round(3).to_string(index=False))
        allr.append(x)
    d,s,b=[pd.concat(items,ignore_index=True) for items in zip(*allr)]
    a=[]
    for (c,pair),f in d[d.cut==20].groupby(['project','path'],sort=False):
        for name,g in [('all',f),('equal',f[f.equal]),('equal_changed',f[f.hidden])]:
            z=g.retention.dropna()
            a.append([c,pair,name,len(g),len(z),len(g)-len(z),*z.quantile([.25,.5,.75]).tolist()])
    r=pd.DataFrame(a,columns='project path group total valid excluded q25 median q75'.split())
    print(r.query('path=="BC"').round(4).to_string(index=False))
    for name,val in [('paths',d),('means',s),('intervals',b),('retention',r)]:
        val.to_csv(out/(name+'.tsv'),sep='\t',index=False,mode='x',float_format='%.15g')
