"""Numerical cross-checks for the marker and discrepancy identities. No proof uses floats."""
from cmath import exp
from math import gcd, pi, prod, sin
from periods import ROOT, factor, primitive
import json


def check(m, counts, n):
    raw = [(x, counts[(x*x-n) % m]) for x in range(m) if counts[(x*x-n) % m]]
    length = len(raw)
    seq = tuple(w for x, w in raw)
    d = primitive(seq)
    if d == 1:
        return 0, 0
    parts = []
    for p, e in factor(m):
        sq = pow(n, (p-1)//2, p) == 1
        if not sq and e > 1:
            return 0, 0  # effective modulus is smaller and checked separately
        u = p**e
        scale = pow(m//u, -1, u)
        mark = {(x*scale) % u for x, _ in raw if not sq or (x*x-n) % u == 0}
        if sq:
            assert len(mark) == 2
        parts.append((u, sq, mark))
    least_two = min(w & -w for w in seq)
    markers = [x for x, w in raw if w & -w == least_two]
    assert len(markers) == prod(len(s) for _, _, s in parts)
    offsets = [x/m-i/length for i, (x, _) in enumerate(raw)]
    discrepancy = max(offsets)-min(offsets)+1/length
    product = 1.0
    for h in (1, 2, 4, 8, 16):
        direct = sum(exp(2j*pi*h*x/m) for x in markers)/len(markers)
        local = [(sq, sum(exp(2j*pi*h*x/u) for x in s)/len(s))
                 for u, sq, s in parts]
        assert abs(direct-prod(v for _, v in local)) < 1e-10
        product *= prod(abs(v) for sq, v in local if sq)
        if h % (length//d) != 0:
            assert abs(direct) <= pi*h*discrepancy+1e-10
    exact = prod(abs(sin(64*pi*min(s)/u)/(32*sin(2*pi*min(s)/u)))
                 for u, sq, s in parts if sq)
    assert abs(product-exact) < 1e-10
    return 1, int(length > d)


if __name__ == '__main__':
    assert __debug__, 'Run without optimisation'
    checked = early = 0
    for m in range(3, 502, 2):
        counts = [0]*m
        for x in range(m):
            counts[x*x % m] += 1
        for n in range(1, m):
            if gcd(m, n) == 1:
                c, e = check(m, counts, n)
                checked += c
                early += e
    result = dict(limit=501, variable_effective_lists=checked, early=early)
    print(result)
    (ROOT/'symmetry_harmonics.json').write_text(json.dumps(result, indent=2)+'\n')
