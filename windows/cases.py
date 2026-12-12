"""New addresses on known local patterns, with zero-based, cyclic indices."""
from pathlib import Path
from random import Random

ROOT=Path(__file__).resolve().parent
rng=Random(448484)

def panel():
    seen=set()
    for line in (ROOT.parent/'speed'/'inputs.txt').read_text().splitlines():
        shape,e,p,q,kind,n=line.split()
        e,p,q,n=map(int,(e,p,q,n))
        if e not in (5,6,7,8,9,10,12) or kind not in ('SS','SN','NS'):
            continue
        if (p,q,kind) in seen:
            continue
        seen.add((p,q,kind))
        length=((p+(1 if kind[0]=='S' else -1))//2)*((q+(1 if kind[1]=='S' else -1))//2)
        for address,period in [('raw',p*q),('rank',length)]:
            for size in (['64','4096','long'] if address=='raw' else ['64','long']):
                width=period//16 if size=='long' else int(size)
                yield shape,e,p,q,kind,n,address,size,width,rng.randrange(period)

if __name__=='__main__':
    for row in panel():
        print(*row)
