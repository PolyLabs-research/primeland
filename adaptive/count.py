"""Count the complete histogram using private workers and an optional size rule."""
import argparse
from math import gcd,isqrt
from study import (HERE,compile_engine,build,Path,TemporaryDirectory,sys,csv,subprocess,os)

POLICIES=['learn','rate','taper','fixed','static','dynamic','2048','3072']


def histogram(p,q,n,policy='learn'):
    if policy not in POLICIES:
        raise ValueError('Unknown scheduling policy.')
    def prime(x):
        return x>2 and x%2==1 and all(x%k for k in range(3,isqrt(x)+1,2))
    if not 3<=p<q<3_000_000 or not prime(p) or not prime(q):
        raise ValueError('Supply distinct odd primes with 3 ≤ p < q < 3,000,000.')
    if gcd(n,p*q)!=1:
        raise ValueError('N must be coprime to p and q.')
    n%=p*q
    kind=''.join('S' if pow(n,(r-1)//2,r)==1 else 'N' for r in (p,q))
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        if policy in ('static','dynamic'):
            exe=build(work/'old',policy=='static',False)
            arg='1024'
        elif policy in ('2048','3072'):
            from widths import build as build_widths
            exe=build_widths(work)
            arg=policy
        else:
            exe=compile_engine(work,HERE/'engine.cpp')
            arg=policy
        env=dict(os.environ,OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true')
        env.setdefault('OMP_NUM_THREADS','16')
        env.setdefault('OMP_PLACES','{0}:'+env['OMP_NUM_THREADS']+':1')
        out=subprocess.check_output([exe,arg],text=True,env=env,
            input=f'0 0 {p} {q} {kind} {n} 0 0\n')
    hdr,data=out.split('\n',1)
    sec,kib=hdr.split()
    bins=[tuple(map(int,row.split())) for row in data.splitlines()]
    a,b=((r+(1 if s=='S' else -1))//2 for r,s in zip((p,q),kind))
    if sum(f for _,f in bins)!=p*q or sum(x*f for x,f in bins)!=p*a*b:
        raise ValueError('Histogram consistency check failed.')
    return bins,float(sec),int(kib)/1024


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ['p','q','N']:
        parser.add_argument(key,type=int)
    parser.add_argument('--policy',choices=POLICIES,default='learn')
    args=parser.parse_args()
    try:
        bins,sec,mib=histogram(args.p,args.q,args.N,args.policy)
    except ValueError as e:
        parser.error(str(e))
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['count','frequency'])
    writer.writerows(bins)
    print(f'{args.policy}, {args.p*args.q:,} starts, {len(bins):,} occupied bins, '
          f'{sec:.4f} s, {mib:.2f} MiB peak RSS',file=sys.stderr)
