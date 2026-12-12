"""Fixed population panel and local checks at the three larger scales."""
import csv
from pathlib import Path
from math import isqrt
from diagonal import prime

HERE=Path(__file__).resolve().parent
RATIOS=(118,160,230,541)


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def above(n):
    x=n+1
    while not prime(x):
        x+=1
    return x


def panel():
    for e in range(4,10):
        for ratio in RATIOS:
            p=above(isqrt(100*10**e//ratio))
            q=above(ratio*p//100)
            yield e,ratio,p,q,1
    cases=read(HERE.parent/'decay'/'reference.csv')
    for e in (10,12):
        for ratio in RATIOS:
            (p,q),={(int(t['p']),int(t['q'])) for t in cases if int(t['ratio'])==ratio
                    and int(t['band'])==e and t['block']=='0'}
            yield e,ratio,p,q,1


def extra():
    for e,t in enumerate(read(HERE.parent/'limits'/'moments.csv')[-3:],13):
        yield e,0,int(t['p']),int(t['q']),0


def request(rows):
    return ''.join(f'{p} {q} {full}\n' for _,_,p,q,full in rows)


if __name__=='__main__':
    print(request(panel()),end='')
