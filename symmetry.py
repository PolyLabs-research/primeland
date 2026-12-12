"""Reconcile the two full censuses and check each exception by ordered pairs in Python."""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from math import gcd, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from certify import least, split
from periods import ROOT


def scan(source, tmp):
    binary = str(Path(tmp)/source)
    run(['g++', '-std=c++17', '-O3', '-fopenmp', str(ROOT/(source+'.cpp')),
         '-o', binary], check=True)
    output = run([binary], check=True, capture_output=True, text=True).stdout
    return [(key, tuple(map(int, data))) for key, *data in csv.reader(output.splitlines())]


def panels():
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
    cases = {}
    for k in range(1, 6):
        for ps in combinations(primes, k):
            m = prod(ps)
            if k == 5:
                if m <= 160000:
                    cases[m] = ('five', k)
            elif m <= 50000:
                cases[m] = ('main', k)
                if m <= 15000:
                    cases[3*m] = ('control', k)
    return cases


def verify_exception(m, b, n, size, period):
    assert gcd(n, m) == 1
    assert prod(p for p, _ in split(m) if pow(n, (p-1)//2, p) != 1) == b
    mass = [0]*m
    for u in range(1, m):
        if gcd(u, m) == 1:
            mass[(u+n*pow(u, -1, m))*((m+1)//2) % m] += 1
    seq = [x for x in mass if x]
    assert len(seq) == size and least(seq) == period and 1 < period < size


def save(name, fields, data):
    with (ROOT/name).open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(fields.split())
        writer.writerows(data)


def main():
    assert __debug__, 'Run without optimisation'
    with TemporaryDirectory() as tmp:
        original = scan('symmetry', tmp)
        audit = scan('symmetry_audit', tmp)
    cases = panels()
    exceptions = [v for key, v in original if key == 'E']
    assert exceptions == [v for key, v in audit if key == 'E']
    short = Counter()
    for row in exceptions:
        verify_exception(*row)
        short[row[:2]] += 1
    totals = defaultdict(Counter)
    stats = defaultdict(Counter)
    profiles = [v for key, v in original if key == 'P']
    for m, b, length, divisor, count, early in profiles:
        primes = [p for p, _ in split(m)]
        assert m in cases and m % b == 0 and not totals[m][b]
        assert count == prod((p-1)//2 for p in primes)
        assert length == prod((p-1)//2 + int(b % p != 0) for p in primes)
        assert divisor == prod((p-1)//2 if b % p == 0 else gcd(2, (p-3)//2)
                               for p in primes)
        assert early == short[m, b]
        totals[m][b] = count
        if divisor == length:
            stats[m]['constant'] += count
        else:
            stats[m]['variable'] += count
            stats[m]['short'] += early
            stats[m]['forced'] += count if divisor == 1 else 0
    assert set(totals) == set(cases)
    for m, hist in totals.items():
        assert sum(hist.values()) == prod(p-1 for p, _ in split(m))
    assert [(m, stats[m]['variable'], stats[m]['constant']) for m in sorted(cases)] == [
        v for key, v in audit if key == 'M']
    assert [(stats[m]['variable'], stats[m]['short']) for m in (1155, 15015)] == [
        (420, 2), (5400, 0)]
    save('symmetry_profiles.csv', 'modulus nonsquare_product length count_gcd residues short',
         profiles)
    save('symmetry_exceptions.csv', 'modulus nonsquare_product residue length period', exceptions)
    rows = []
    for panel, k in sorted(set(cases.values()), key=lambda v: (v[0] == 'control', v[1])):
        batch = [stats[m] for m in cases if cases[m] == (panel, k)]
        total = sum(batch, Counter())
        row = [panel, k, len(batch), sum(bool(t['short']) for t in batch),
               total['constant'], total['variable'], total['forced'], total['short']]
        rows.append(row)
        print(*row)
    save('symmetry_summary.csv',
         'panel primes_over_3 moduli affected_moduli constant variable gcd_one short', rows)


if __name__ == '__main__':
    main()
