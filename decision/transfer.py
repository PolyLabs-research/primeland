"""Paired interval summary for the optional legacy comparison."""
from pathlib import Path
import numpy as np
import csv
HERE=Path(__file__).resolve().parent
names=['archive','retain143','split143']


def main():
    with (HERE/'legacy.csv').open() as f:
        rows=list(csv.DictReader(f))
    for bits in (40,48):
        a=np.zeros((192,3,3,2))
        for r in rows:
            if int(r['bits'])==bits:
                i,j,m=int(r['block']),int(r['pass']),names.index(r['mode'])
                assert not np.any(a[i,j,m])
                a[i,j,m]=int(r['scanner_ns']),int(r['complete_ns'])
        assert np.all(a>0)
        b=a.mean(axis=1)/64
        rng=np.random.default_rng(32100+bits)
        sums=np.empty((40000,3,2))
        for i in range(0,40000,500):
            sums[i:i+500]=b[rng.integers(192,size=(500,192))].sum(axis=1)
        for m in (1,2):
            for t in (0,1):
                times=b.mean(axis=0)[:,t]
                ratios=100*(1-sums[:,m,t]/sums[:,0,t])
                print(bits,names[m],['scan','complete'][t],
                      *[round(x,4) for x in (times[0],times[m],100*(1-times[m]/times[0]),
                                             *np.quantile(ratios,[.025/4,1-.025/4]))])


if __name__=='__main__':
    main()
