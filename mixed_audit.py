"""Independent raw scan of the finite mixed witnesses. Peak histogram about 100 MiB."""
from array import array
from math import gcd, prod
import csv
from periods import ROOT, factor, local, primitive


def audit(m, q, n, expected):
    assert gcd(n, m) == 1 and q in (5, 7, 11) and m % q == 0 and m % (q*q) != 0
    lengths = []
    for p, e in factor(m):
        square = pow(n, (p-1)//2, p) == 1
        assert square == (p != q)
        lengths.append(local(p, e, square)[0])
    assert prod(lengths) == expected
    counts = array('I', [0])*m
    for d in range(m):
        counts[d*d % m] += 1
    seq = tuple(v for x in range(m) if (v := counts[(x*x-n) % m]))
    assert len(seq) == primitive(seq) == expected


if __name__ == '__main__':
    assert __debug__, 'Run without optimisation'
    with (ROOT/'mixed_examples.csv').open() as f:
        rows = [tuple(map(int, row.values())) for row in csv.DictReader(f)]
    assert len({(m, q) for m, q, n, expected in rows}) == len(rows) == 180
    for row in rows:
        audit(*row)
    print(len(rows), 'witnesses checked at', sum(r[0] for r in rows), 'raw positions')
