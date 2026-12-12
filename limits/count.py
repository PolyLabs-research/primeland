"""Full width-p histogram on a known pair of odd primes."""
import argparse
from sweep import HERE,TemporaryDirectory,Path,sys,FIELDS,compile_engine,one,validate
from targets import make_case,totals


def histogram(p,q,n,width=3072,workers=16):
    if not 1<=width<=131072:
        raise ValueError('Request between 1 and 131,072 phases.')
    if not 1<=workers<=1024:
        raise ValueError('Select between 1 and 1,024 workers.')
    if q>4194304:
        raise ValueError('This full counter accepts q up to 4,194,304.')
    case=make_case(p,q,n)
    with TemporaryDirectory() as tmp:
        exe=compile_engine(Path(tmp),HERE/'engine.cpp')
        vals,hist=one(exe,case,workers,width)
    labels=['0',str(workers),'0','0',str(width)]
    meta=dict(zip(FIELDS,labels+vals))
    validate(meta,labels,case,hist)
    totals(hist,case)
    return hist,meta


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    for k in ['p','q','N']:
        args.add_argument(k,type=int)
    args.add_argument('--width',type=int,default=3072,help='Requested phases before end taper')
    args.add_argument('--workers',type=int,default=16,help='One thread per CPU, starting at CPU 0')
    options=args.parse_args()
    try:
        hist,meta=histogram(options.p,options.q,options.N,options.width,options.workers)
    except ValueError as e:
        args.error(str(e))
    print('count,frequency')
    sys.stdout.write(hist.replace(' ',','))
    print(f"{options.p*options.q:,} starts, {len(hist.splitlines()):,} occupied bins, "
          f"{meta['chunks']} chunks, largest {meta['widest']} phases, "
          f"{float(meta['seconds']):.4f} s, {int(meta['peak_kib'])/1024:.2f} MiB",file=sys.stderr)
