"""Print a complete exact histogram with one 1 MiB shared lookup table."""
import argparse
import csv
import sys
from math import gcd, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from measure import compile_engine,execute


def histogram(p,q,n):
    def odd_prime(x):
        return x>2 and x%2==1 and all(x%k for k in range(3,isqrt(x)+1,2))
    if not 3<=p<q<3_000_000 or not odd_prime(p) or not odd_prime(q):
        raise ValueError('Supply distinct odd primes with 3 ≤ p < q < 3,000,000.')
    if gcd(n,p*q)!=1:
        raise ValueError('N must be coprime to p and q.')
    n%=p*q
    kind=''.join('S' if pow(n,(r-1)//2,r)==1 else 'N' for r in (p,q))
    with TemporaryDirectory() as tmp:
        exe=compile_engine(Path(tmp),'follow.cpp')
        sec,peak,data=execute(exe,'narrow',f'0 0 {p} {q} {kind} {n} 0 0')
    bins=[tuple(map(int,s.split())) for s in data.splitlines()]
    a,b=((r+(1 if k=='S' else -1))//2 for r,k in zip((p,q),kind))
    assert sum(f for v,f in bins)==p*q and sum(v*f for v,f in bins)==p*a*b
    return bins,float(sec),int(peak)/1024


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('p','q','N'):
        parser.add_argument(arg,type=int)
    args=parser.parse_args()
    try:
        bins,seconds,mib=histogram(args.p,args.q,args.N)
    except ValueError as e:
        parser.error(str(e))
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['count','frequency'])
    writer.writerows(bins)
    print(f'{args.p*args.q:,} starts, {len(bins):,} occupied bins, '
          f'{seconds:.4f} s, {mib:.2f} MiB peak RSS',file=sys.stderr)
