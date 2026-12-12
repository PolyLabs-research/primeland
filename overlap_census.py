"""Exhaust both maps, checking shortest periods by two separate constructions."""
import csv
from collections import Counter, defaultdict
from math import gcd, lcm, prod
from periods import ROOT, factor, primitive, word
from certify import least


def census(m, writer):
    primes = [p for p, e in factor(m)]
    assert prod(primes) == m
    squares = {p: {x*x % p for x in range(1, p)} for p in primes}
    inverses = [(u, pow(u, -1, m)) for u in range(1, m) if gcd(u, m) == 1]
    counts = defaultdict(Counter)
    shortened = {}
    for n, _ in inverses:
        b = prod(p for p in primes if n % p not in squares[p])
        seq = word(m, n)
        d = primitive(seq)
        # Count ordered pairs and use the prefix function instead of a rotation search.
        freq = [0]*m
        for u, inv in inverses:
            freq[((u + n*inv)*((m+1)//2)) % m] += 1
        check = [v for v in freq if v]
        assert check == list(seq) and least(check) == d
        if 1 < d < len(seq):
            shortened[n] = (len(seq), d)
        counts[b][d] += 1
    assert len(counts) == 2**len(primes)
    width = 1
    full = varying = 0
    for b, hist in sorted(counts.items()):
        assert sum(hist.values()) == prod((p-1)//2 for p in primes)
        active = any(p > 3 and b % p for p in primes)
        predicted = prod((p-1)//2 + int(b % p != 0) for p in primes) if active else 1
        assert hist[predicted] and all(predicted % d == 0 for d in hist)
        if active:
            full += hist[predicted]
            varying += sum(hist.values())
        for d, count in sorted(hist.items()):
            writer.writerow([m, b, predicted, d, count])
            width = lcm(width, d)
    print(m, len(inverses), 'residues, common repeat', width, 'full variable lists',
          full, 'of', varying, 'shorter', shortened)
    return shortened


if __name__ == '__main__':
    assert __debug__, 'Run without optimisation'
    with (ROOT/'overlap_census.csv').open('w', newline='') as out:
        writer = csv.writer(out)
        writer.writerow(['modulus', 'nonsquare_product', 'predicted_period',
                         'shortest_period', 'residues'])
        assert census(1155, writer) == {962: (36, 18), 1112: (36, 12)}
        assert not census(15015, writer)
