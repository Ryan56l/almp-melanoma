"""使用独立目录复算 F2 和三个事后状态所需输入。"""
import argparse,csv,subprocess,sys
from pathlib import Path
import settings

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--db',type=Path)
    parser.add_argument('--hallmark',type=Path)
    parser.add_argument('--geo-matrix',type=Path)
    parser.add_argument('--extra-geo',action='store_true')
    parser.add_argument('--rscript',help='Rscript or absolute path to the Rscript executable')
    parser.add_argument('--verify-only',action='store_true')
    args=parser.parse_args()
    audit=settings.initialize(args)
    print('Verified',len(audit),'inputs including the membership of 50 signatures.',flush=True)
    if args.verify_only:return
    f=settings.P
    private=f.parent/'private'
    if f.exists() or private.exists():
        raise FileExistsError('Choose a directory without f2/ or private/ subfolders')
    f.mkdir(parents=True)
    private.mkdir()
    with (f/'checks.tsv').open('x',encoding='utf-8',newline='') as stream:
        w=csv.writer(stream,delimiter='\t')
        w.writerow(['file','sha256_observed','original_bytes'])
        w.writerows(audit)
    import pairing,scoring,resampling,controls,direct,states,summarize
    for c in 'PKR':
        print('Project '+c,flush=True)
        pairing.initialize(c)
        scoring.run(c)
        states.build(c)
        resampling.boot(c)
        controls.run(c)
        direct.run(c)
        if args.extra_geo:
            import extra_geo
            extra_geo.run(c)
    if args.extra_geo:
        import pandas as pd
        for name in ['geo_equal_pp','geo_raw_pp']:
            pairing.out(pd.concat([pairing.j.tab(f/c/(name+'.tsv')) for c in 'PKR']),f/(name+'_all.tsv'))
    if args.rscript:
        subprocess.run([args.rscript,str(settings.root/'check.R'),'P','K','R'],cwd=f,check=True)
    summarize.run()
    print('Finished. Keep f2/input/, *.npz and private/ local.')
if __name__=='__main__':
    main()
