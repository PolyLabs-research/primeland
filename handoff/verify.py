"""Rebuild complete scan traces from the hidden factors and public schedules.

The labelled calculation is an independent check only. It never chooses a route.
"""
from bisect import bisect_left
from functools import lru_cache
import argparse
import csv
from cases import HERE, WIDTHS, start, groups, fingerprint, json, isqrt

DEPTH = 12032
BASE = (DEPTH,256,8192,0,0,0)
K = (1,15,35,20,30,63)
MODULI = (64,9,5,7,11,13,17,19,23,29)


@lru_cache(None)
def periodic(r, residue):
    """Repeat the quadratic-residue flags in an arbitrary-precision integer."""
    origin = int(r == 64 and residue % 4 == 1)
    length = 32 if r == 64 else r
    squares = {x*x % r for x in range(r)}
    word = sum(1 << i for i in range(length) if ((origin+2*i)**2-residue) % r in squares)
    repeats = (DEPTH + 2*length - 2)//length
    return word * (((1 << (repeats*length))-1) // ((1 << length)-1))


def tests(n, count):
    m = start(n)
    bits = (1 << count)-1
    for r in MODULI:
        phase = (m//2) % 32 if r == 64 else (m*pow(2,-1,r)) % r
        bits &= periodic(r,n % r) >> phase
    return bits.bit_count()


@lru_cache(None)
def splits(mult):
    return [(a,mult//a) for a in range(1,mult+1) if mult%a == 0]


def solutions(p,q,k):
    # A successful difference of squares gives (x-y)(x+y) = M p q.
    # A proper gcd places p and q on opposite sides as both exceed M.
    # The other factors must therefore come from a divisor split of M.
    mult = K[k] if K[k]%2 else 4*K[k]
    target = mult*p*q
    x0 = isqrt(target-1)+1
    x0 += (x0 & 1) != (target%4 in (0,1))
    for a,b in splits(mult):
        low,high = a*p,b*q
        if (low+high) % 2:
            continue
        x = (low+high)//2
        if (x-x0) % 2 == 0:
            yield ((x-x0)//2, p if low<high else q)


def trace(p,q,schedules):
    n = p*q
    ends,ids,plans = schedules
    prefix,extra,bonus,tail = plans[ids[bisect_left(ends,n)]]
    seq = [(k,0,prefix[k],0) for k in range(3)]
    seq.extend((k,BASE[k],extra[k],1) for k in range(6))
    seq.extend([(0,DEPTH+extra[0],bonus,2),(2,BASE[2],tail,3)])
    prefix_visits = DEPTH
    total = 0
    for k,first,length,stage in seq:
        if not length:
            continue
        best = min(((j,d) for j,d in solutions(p,q,k) if first<=j<first+length),default=None)
        if best is not None:
            j,d = best
            total += j-first+1
            if k == stage == 0:
                prefix_visits = total
            return d,k,stage,j,prefix_visits,tests(n,prefix_visits),total
        total += length
    return 0,0,0,0,DEPTH,tests(n,DEPTH),total


def verify(folder):
    schedules = json.loads((folder/'run.json').read_text())['schedules']
    with (folder/'blocks.csv').open() as f:
        table = list(csv.DictReader(f))
    rows = {(r['source'],int(r['bits']),int(r['block'])):r for r in table}
    assert len(rows) == len(table)
    total = hits = 0
    for b in WIDTHS:
        seen = set()
        for group,_,j,pairs in groups(b):
            key = (group,b,j)
            row = rows.pop(key)
            ns = [p*q for p,q in pairs]
            assert all(p<q and p.bit_length()==q.bit_length()==b//2 and (p*q).bit_length()==b
                       for p,q in pairs)
            assert len(ns)==len(set(ns)) and not seen.intersection(ns)
            seen.update(ns)
            assert fingerprint(ns)==row['products'] and fingerprint(pairs)==row['labels'],key
            records = [trace(p,q,schedules[str(b)]) for p,q in pairs]
            assert fingerprint(records)==row['trace'],key
            found = sum(bool(r[0]) for r in records)
            early = sum(bool(r[0]) and r[1]==r[2]==0 for r in records)
            assert (len(ns),found,early,sum(r[6] for r in records)) == tuple(
                int(row[v]) for v in ('size','hits','prefix_hits','visits'))
            if group=='close':
                assert early==len(pairs)
            hits += found
            total += len(ns)
        print(b,len(seen),'checked')
    assert not rows
    print(total,'independent records agree,',hits,'window hits')


if __name__ == '__main__':
    from pathlib import Path
    p = argparse.ArgumentParser()
    p.add_argument('folder',type=Path,nargs='?',default=HERE)
    verify(p.parse_args().folder)
