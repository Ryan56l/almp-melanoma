"""审稿人可在复算后用本脚本逐表核对无病例标识的统计数值。"""
import argparse
from pathlib import Path
import numpy as np,pandas as pd

def read(p):
    return pd.read_csv(p,sep='\t',float_precision='round_trip')

def compare(out,expected):
    x=read(out)
    y=read(expected)
    pd.testing.assert_frame_equal(x,y,check_dtype=False,rtol=1e-9,atol=1e-9)
    print('Matched',out.name,len(y))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    f=args.out/'f2'
    expected=Path(__file__).resolve().parent/'expected'
    for path in sorted(expected.glob('*.tsv')):
        if path.name.startswith('geo_') and not (f/path.name).exists():
            print('Optional file absent',path.name)
            continue
        compare(f/path.name,path)
    if (f/'gsva_all.tsv').exists():
        x=read(f/'gsva_all.tsv')
        assert len(x)==18 and x.n.sum()==2700 and x.max_abs.max()<=1e-6 and x.above_tol.sum()==0
        print('GSVA check passed for 2,700 scores.')
    else:print('Optional GSVA check absent')
    for c,n in zip('PKR',[140,110,54]):
        with np.load(args.out/'private'/(c+'.npz')) as data:
            assert sorted(data.files)==['A1','A2','B1','B2','C1','C2']
            assert all(data[key].shape==(n,50) and np.isfinite(data[key]).all() for key in data.files)
        m=read(args.out/'private'/(c+'.tsv'))
        assert len(m)==50 and (m.M2>m.M3).sum()==48
        with np.load(f/c/'scores.npz') as z,np.load(args.out/'private'/(c+'.npz')) as v:
            for i,k in enumerate('ab',start=1):
                for state,index in [('B','2'),('C','3')]:
                    assert np.array_equal(v[state+str(i)],z[k+index][0])
        mm=read(f/c/'masks.tsv')
        assert mm['mask'].value_counts().to_dict()=={'uniform':199,'matched':199,'true':1}
        assert mm.sha256.nunique()==399 and mm.max_error.max()<1.e-12
        print('States, controls and empirical memberships verified for',c)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Python assertions are required')
    main()
