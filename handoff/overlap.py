"""Validate distinct inputs across the trials. Optionally compare earlier studies."""
import argparse
import gzip
import sys
from pathlib import Path
from cases import HERE, WIDTHS, groups, json
from sparse import DESIGN, GROUPS, make


def audit(archive=None):
    if archive:
        with gzip.open(archive/'public.json.gz','rt') as f:
            old=json.load(f)
        sys.path.insert(0,str(HERE.parent/'decision'))
        from follow import fresh, products
    count=0
    for b in WIDTHS:
        main={p*q for _,_,_,pairs in groups(b) for p,q in pairs}
        if b in DESIGN:
            extra={p*q for j in range(GROUPS) for p,q in make(b,j)[0]}
            assert not main.intersection(extra)
            main.update(extra)
        count+=len(main)
        if archive:
            historical={int(n) for n in old[f'ordinary-{b}']}
            decision=set()
            if b in (40,48):
                for tag in ('A','B'):
                    decision.update(products(b,tag)[0].tolist())
                    decision.update(fresh(b,tag)[0].tolist())
                decision.update(products(b,'fit')[0].tolist())
            print(b,'bits, earlier ordinary archive',len(main & historical),
                  'earlier decision study',len(main & decision))
    assert count==593920
    print(count,'different products across both trials')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--archive',type=Path)
    audit(parser.parse_args().archive)
