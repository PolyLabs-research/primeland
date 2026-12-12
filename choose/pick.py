"""Select an outer width for a supplied midpoint grid. Optional exact count."""
import argparse
from math import gcd,isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from cases import ROOT,cutoff
from fit import WIDTHS


def prime(n):
    return n>2 and n%2==1 and all(n%d for d in range(3,isqrt(n)+1,2))


def query(p,q,n):
    if not 2048<p<q<3000000 or not prime(p) or not prime(q):
        raise ValueError('Supply two primes with 2048 < p < q < 3000000.')
    if gcd(n,p*q)!=1:
        raise ValueError('The product remainder must be coprime to both primes.')
    n%=p*q
    kind=''.join('S' if pow(n,(r-1)//2,r)==1 else 'N' for r in (p,q))
    a,b=((r+(1 if s=='S' else -1))//2 for r,s in zip((p,q),kind))
    lo,hi=(cutoff(p*q,a*b,p,up)[0] for up in (False,True))
    if lo is None or hi is None or hi-lo<=64:
        raise ValueError('This grid needs a wider separation between the two cutoffs.')
    return (0,0,p,q,kind,n,lo,hi)


def pick(queries,count):
    with TemporaryDirectory() as work:
        path=Path(work)/'jobs'
        path.write_text(''.join(' '.join(map(str,(*case,int(count))))+'\n' for case in queries))
        result=subprocess.check_output(['bash','bench.sh','pick',str(path)],cwd=ROOT,text=True)
    return [line.split() for line in result.splitlines()]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('p','q','N'):
        parser.add_argument(key,type=int)
    parser.add_argument('--count',action='store_true',help='also count both tails exactly')
    args=parser.parse_args()
    p,q=args.p,args.q
    try:
        case=query(p,q,args.N)
    except ValueError as e:
        parser.error(str(e))
    if not (0.98e10<=p*q<=1.02e12 and 1.1<=q/p<=6.26) or case[4]=='NN':
        print('This grid is outside the tested ranges or product classes.')
    row=pick([case],args.count)[0]
    print(f'Chosen width {row[0]} with pieces of 64. The timing model was fitted on a Ryzen AI Max+ 395.')
    for w,rate in zip(WIDTHS,row[1:5]):
        print(f'{w:4d} steps   {100*float(rate):7.3f}% predicted to need subdivision')
    if args.count:
        print(f'{int(row[5]):,} sparse starts at or below {case[6]:,}')
        print(f'{int(row[6]):,} dense starts at or above {case[7]:,}')
        print(f'{int(row[7]):,} starts sent to subdivision and {int(row[8]):,} checked individually')
