"""Exact period from occurrences of the less frequent weights, for unit products."""
from bisect import bisect_left
from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd, prod


def factors(h):
    p = 3
    while p*p <= h:
        if h % p == 0:
            m = 1
            while h % p == 0:
                h //= p
                m *= p
            yield p, m
        p += 2
    if h > 1:
        yield h, h


@lru_cache(maxsize=256)
def local(m, n):
    roots = [0]*m
    for d in range(m):
        roots[d*d % m] += 1
    return [(x, w) for x in range(m) if (w := roots[(x*x-n) % m])]


def halves(h, n):
    """Split local supports into two groups, projecting every term into Z/h."""
    groups = [[(0, 1)], [(0, 1)]]
    parts = [(m, local(m, n % m)) for _, m in factors(h)]
    for m, entries in sorted(parts, key=lambda z: -len(z[1])):
        j = int(len(groups[0]) > len(groups[1]))
        scale = (h//m)*pow(h//m, -1, m)
        groups[j] = [((x+scale*y) % h, w*v) for x, w in groups[j] for y, v in entries]
    return sorted(groups, key=len)


def classify(points):
    grouped = defaultdict(list)
    for x, w in points:
        grouped[w].append(x)
    return grouped


def prime_divisors(k):
    p = 2
    while p*p <= k:
        if k % p == 0:
            yield p
            while k % p == 0:
                k //= p
        p += 1
    if k > 1:
        yield k


def measure(h, n, trace=None):
    """Return effective length, period, count divisor and diagnostic effort.

    Only rank queries count as probes. Local masks, the two group lists and
    sorting the required occurrence classes cost additional work.
    """
    assert h >= 3 and h % 2 and gcd(n, h) == 1
    # Nonsquare prime powers already repeat at p.
    h = prod(p if pow(n, (p-1)//2, p) != 1 else m
             for p, m in factors(h))
    a, b = halves(h, n)
    length = len(a)*len(b)
    ga, gb = classify(a), classify(b)
    counts = Counter()
    for w, xs in ga.items():
        for v, ys in gb.items():
            counts[w*v] += len(xs)*len(ys)
    if len(counts) == 1:
        return length, 1, length, 0, 0, 0
    divisor = gcd(*counts.values())
    # The reflected block can have at most one unpaired position.
    ceiling = divisor
    if divisor % 2 == 0 and sum((v//divisor) % 2 for v in counts.values()) > 1:
        ceiling //= 2
    if ceiling == 1:
        return length, length, divisor, 0, 0, 0

    left = [x for x, _ in a]
    right = sorted(x for x, _ in b)
    offset = sum(bisect_left(right, h-x) for x in left)
    ranks, positions = {}, {}
    order = sorted(counts, key=lambda w: (counts[w], w))[:-1]

    def rank(z):
        if z not in ranks:
            ranks[z] = sum(bisect_left(right, z-x)+bisect_left(right, z+h-x)
                           for x in left) - offset
        return ranks[z]

    def holds(k):
        nonlocal checks
        for w in order:
            if w not in positions:
                positions[w] = sorted((x+y) % h for v, xs in ga.items() if w % v == 0
                                      for x in xs for y in gb.get(w//v, ()))
                assert len(positions[w]) == counts[w]
            points = positions[w]
            step = len(points)//k
            for i in range(len(points)-step):
                checks += 1
                x, y = points[i], points[i+step]
                if trace is not None:
                    trace.append((k, w, x, y, rank(x), rank(y)))
                if rank(y)-rank(x) != length//k:
                    return False
        return True

    copies = 1
    checks = 0
    trials = 0
    for p in prime_divisors(ceiling):
        k = p
        while ceiling % k == 0:
            trials += 1
            if not holds(k):
                break
            copies *= p
            k *= p
    return length, length//copies, divisor, len(ranks), checks, trials
