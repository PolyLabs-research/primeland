"""Replay the proof through 13 independently of the certificate generator."""
from array import array
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, lcm, prod
from periods import ROOT, factor, local, primitive

PRIMES = (3, 5, 7, 11, 13)


def passes(d, squares, ns):
    # Lower Taylor bound at the upper angle, using Horner's rule.
    bound = prod(F(q+1, (q-1)**2) for q in ns)
    for m in squares:
        t = F(484, 49*m*m)
        lower = 1 - t*(360 - t*(30 - t))/720
        assert lower > 0
        bound *= lower**2
    return F(484, 49)*d*d < bound


def coverage():
    """Verify every tail inequality and enumerate exactly the cases below it."""
    ns_sets = {prod(t) for t in product([1, 5], [1, 7], [1, 11], [1, 13])} - {1}
    pending = set()
    with (ROOT/'overlap_limits.csv').open() as f:
        reader = csv.reader(f)
        assert next(reader) == ['nonsquare_product', *map(str, PRIMES)]
        for row in reader:
            b, *limits = map(int, row)
            ns_sets.remove(b)
            assert len(limits) == len(PRIMES)
            ns = [p for p in PRIMES if b % p == 0]
            low = []
            for p, m in zip(PRIMES, limits):
                if p in ns:
                    assert m == 0
                    continue
                assert m > 1
                [(r, e)] = factor(m)
                assert r == p
                a, varying = local(p, e, True)
                j = (p+1)//2 + (p-1)*((e-1)//2)
                assert varying and a >= 4 and j >= 3
                others = [q for q in PRIMES if q not in ns and q != p]
                assert passes(F(j, a), [m, *others], ns)
                low.append([p**k for k in range(e)])
            for values in product(*low):
                s = prod(values)
                if s not in (1, 3, 9):
                    pending.add((s*b, b))
    assert not ns_sets
    return pending


@lru_cache(None)
def group_error(m):
    # Check the combined circle at its own modulus in raw integer order.
    root = sum(m//(p**e) for p, e in factor(m))*pow(2, -1, m) % m
    n = root*root % m
    assert gcd(n, m) == 1
    square = bytearray(m)
    for d in range(m):
        square[d*d % m] = 1
    size = prod(local(p, e, True)[0] for p, e in factor(m))
    lo, hi, count = 0, 0, 0
    for x in range(m):
        if square[(x*x-n) % m]:
            # Empirical CDF minus raw position just before and after the point.
            lo = min(lo, m*count-size*x)
            count += 1
            hi = max(hi, m*count-size*x)
    assert count == size
    return F(hi-lo, size*m)


def raw_period(m, b, n):
    assert 0 < n < m and gcd(m, n) == 1
    size = 1
    for p, e in factor(m):
        sq = pow(n, (p-1)//2, p) == 1
        assert sq == (b % p != 0)
        size *= local(p, e, sq)[0]
    histogram = array('I', [0])*m
    for d in range(m):
        histogram[d*d % m] += 1
    seq = tuple(w for x in range(m) if (w := histogram[(x*x-n) % m]))
    assert primitive(seq) == len(seq) == size
    return size


def example():
    width = 1
    for b, n in [(1, 1), (5, 6007), (7, 6436), (11, 1366), (13, 6931),
                 (65, 12937), (91, 13366)]:
        period = raw_period(15015, b, n)
        width = lcm(width, period)
        print('15015', b, n, period, width)
        if b == 13:
            assert width == 30240
    assert width == 181440


def main():
    assert __debug__, 'Run without optimisation'
    pending = coverage()
    print('Cases required', len(pending))
    methods = Counter()
    positions = 0
    with (ROOT/'overlap_cases.csv').open() as f:
        rows = csv.reader(f)
        next(rows)
        for raw, product_ns, group, n, length in rows:
            m, b = int(raw), int(product_ns)
            pending.remove((m, b))
            if group:
                assert not n and not length
                g = int(group)
                squares = [p**e for p, e in factor(m//b)]
                assert g > 1 and prod(s for s in squares if g % s == 0) == g
                assert passes(group_error(g), squares, [q for q, _ in factor(b)])
                methods[len(list(factor(g)))] += 1
            else:
                assert raw_period(m, b, int(n)) == int(length)
                methods[0] += 1
                positions += m
    assert not pending
    print('Verified', sorted(methods.items()), 'direct raw positions', positions)
    example()


if __name__ == '__main__':
    main()
