"""Matched sparse replacements at two widths with the original batch sizes."""
from cases import HERE, Random, draw, fingerprint
import csv
import json
import argparse
from pathlib import Path

SEED='Primeland sparse replacements / 12 Dec 2026 / v1'
DESIGN={80:(192,16),128:(2048,8)}
GROUPS=192
LEVELS=(0,1,2,4)


def make(b,j):
    n,size=DESIGN[b]
    rng=Random(f'{SEED} {b} {j}')
    seen=set()
    pairs=[draw(rng,b,True,seen) for _ in range(n)]
    pairs.extend(draw(rng,b,False,seen) for _ in range(max(LEVELS)))
    idx=rng.sample(range(n),max(LEVELS))
    return pairs,idx


def order(b,j):
    rng=Random(f'{SEED} timing {b} {j}')
    levels=list(LEVELS)
    rng.shuffle(levels)
    return rng,levels


def check(folder):
    from verify import trace
    with (folder/'sparse-blocks.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len(DESIGN)*GROUPS
    lookup={(int(r['bits']),int(r['block'])):r for r in rows}
    plans=json.loads((HERE/'run.json').read_text())['schedules']
    for b,(n,size) in DESIGN.items():
        seen=set()
        for j in range(GROUPS):
            pairs,idx=make(b,j)
            ns=[p*q for p,q in pairs]
            assert not seen.intersection(ns)
            seen.update(ns)
            row=lookup[b,j]
            assert fingerprint([ns,idx])==row['input'] and fingerprint(pairs)==row['truth']
            ref=[trace(p,q,plans[str(b)]) for p,q in pairs]
            assert fingerprint(ref)==row['trace']
            assert all(t[0] and t[1]==t[2]==0 for t in ref[:n])
            assert row['miss_flags']==''.join(str(int(t[0]==0)) for t in ref[n:])
        assert len(seen)==GROUPS*(n+max(LEVELS))
        print(b,len(seen),'independent checks passed',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path,nargs='?',default=HERE)
    check(p.parse_args().folder)
