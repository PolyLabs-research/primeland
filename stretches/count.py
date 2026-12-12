"""Count extreme starts on a supplied midpoint grid using reflection."""
import argparse
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'choose'))
from pick import query


def count(p,q,n,method):
    case=list(query(p,q,n))
    case[1]=10 if p*q<31622776602 else 11
    code=('fold','two','map2').index(method)
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/'job'
        path.write_text(' '.join(map(str,case+[code]))+'\n')
        out=subprocess.check_output(['bash','bench.sh','count',str(path)],cwd=ROOT,text=True)
    return (*map(int,out.split()),case[-2],case[-1])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('p','q','N'):
        parser.add_argument(key,type=int)
    parser.add_argument('--method',choices=('fold','two','map2'),default='fold')
    args=parser.parse_args()
    try:
        lo,hi,bypass,individual,L,R=count(args.p,args.q,args.N,args.method)
    except ValueError as exc:
        parser.error(str(exc))
    retained=(args.p+1)//2*args.q
    print(f'{lo:,} sparse starts at or below {L:,}')
    print(f'{hi:,} dense starts at or above {R:,}')
    print(f'{args.p*args.q-retained:,} starts counted by reflection')
    print(f'{bypass:,} retained starts bypassed the ordinary block test')
    print(f'{individual:,} retained starts checked individually')
