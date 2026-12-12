"""Build a square attaining the full survivor count at every non-flat study modulus."""
import csv
from fractions import Fraction as F
from math import gcd, prod
from certify import least, split
from square_check import ROOT, cos_upper, cos_lower


def choice(m, arcs):
    components = [q for _, q in split(m)]
    if len(components) == 1:
        return 1, 'prime power'
    for q in components:
        h, gap = arcs[q]
        if cos_upper(F(gap, q)) < cos_lower(F(h, q))*prod(
                cos_lower(F(1, r)) for r in components if r != q):
            # The local dilations are relative to the fractions s/r on the circle.
            a = sum((m//r) * ((h if r == q else 1) * pow(2, -1, r) % r)
                    for r in components)
            return a % m, f'arc at {q}'
    assert m in (15, 45, 75, 195, 255, 3315)
    return (2 if m == 45 else 1), 'direct'


def main():
    assert __debug__, 'Run without optimisation'
    with (ROOT/'square_arcs.csv').open() as f:
        arcs = {m: (h, gap) for m, count, h, gap in
                (map(int, row.values()) for row in csv.DictReader(f))}
    with (ROOT/'bounds.csv').open() as f:
        tests = [int(row['modulus']) for row in csv.DictReader(f)]
    rows = []
    for m in tests:
        if m in (3, 9):
            continue
        root, method = choice(m, arcs)
        n = root*root % m
        assert gcd(n, m) == 1
        # Rebuild it in raw order from a full histogram of squares.
        counts = [0]*m
        for d in range(m):
            counts[d*d % m] += 1
        seq = [w for x in range(m) if (w := counts[(x*x-n) % m])]
        period = least(seq)
        assert period == len(seq), (m, n)
        rows.append((m, root, n, len(seq), period, method))
    with (ROOT/'square_examples.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['modulus', 'root', 'residue', 'survivors', 'period', 'method'])
        writer.writerows(rows)
    print(len(rows), 'full-length square witnesses')


if __name__ == '__main__':
    main()
