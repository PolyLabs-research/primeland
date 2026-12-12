"""Period checks on composite moduli with at least two distinct primes."""
import csv
from collections import Counter
from math import gcd
from multiprocessing import Pool
from pathlib import Path
from random import Random
import sys

from ranks import factors, measure

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from certify import least


def record(stats, result, truth):
    length, period, divisor, queries, checks, trials = result
    assert period == truth
    stats['total'] += 1
    if period == 1:
        stats['constant'] += 1
        return
    stats['variable'] += 1
    stats['original_entries'] += length
    stats['period_entries'] += period
    stats['early'] += int(period < length)
    stats['count_only'] += int(divisor == 1)
    stats['reflection_extra'] += int(divisor != 1 and trials == 0)
    if trials:
        stats['probed'] += 1
        stats['full_after_one_pair_per_prime'] += int(checks == trials and period == length)
        stats['rank_queries'] += queries
        stats['lengths_probed'] += length
        stats['at_most_8_ranks'] += int(queries <= 8)


def exhaustive(h):
    fs = list(factors(h))
    units = [(a, pow(a, -1, h)) for a in range(1, h) if gcd(a, h) == 1]
    early, stats = [], Counter()
    for n, _ in units:
        if any(m > p and pow(n, (p-1)//2, p) != 1 for p, m in fs):
            continue  # require h to be effective
        w = [0]*h
        for a, inv in units:
            w[(a+n*inv)*((h+1)//2) % h] += 1
        seq = list(filter(bool, w))
        result = measure(h, n)
        assert result[0] == len(seq)
        record(stats, result, least(seq))
        if 1 < result[1] < len(seq):
            early.append((h, n, *result))
    return stats, early


def previous():
    known = {}
    profiles = {}
    def read(name):
        with (HERE.parent/name).open() as f:
            yield from csv.DictReader(f)
    for r in read('symmetry_exceptions.csv'):
        known[int(r['modulus']), int(r['residue'])] = int(r['period'])
    assert len(known) == 88
    for r in read('fixed_early.csv'):
        key = int(r['square'])*int(r['nonsquare_product']), int(r['residue'])
        assert known.get(key, int(r['period'])) == int(r['period'])
        known[key] = int(r['period'])
    for row in read('symmetry_profiles.csv'):
        h, q = int(row['modulus']), int(row['nonsquare_product'])
        profiles.setdefault(h, {})[q] = int(row['length'])
    assert len(profiles) == 666
    for (h, n), period in known.items():
        assert measure(h, n)[1] == period
    print('Distinct archived exceptions checked', len(known))
    stats = Counter()
    rng = Random(123925)
    for h, by_q in sorted(profiles.items()):
        ps = list(factors(h))
        if len(ps) == 1:
            continue
        count = h
        for p, _ in ps:
            count = count//p*(p-1)
        selected = set()
        while len(selected) < min(16, count):
            n = rng.randrange(1, h)
            if gcd(n, h) == 1:
                selected.add(n)
        for n in sorted(selected):
            q = 1
            for p, _ in ps:
                if pow(n, (p-1)//2, p) != 1:
                    q *= p
            length = by_q[q]
            truth = 1 if h//q in (1, 3) else known.get((h,n), length)
            result = measure(h, n)
            assert result[0] == length
            record(stats, result, truth)
    return stats


def main():
    assert __debug__
    stats, early = Counter(), []
    jobs = [h for h in range(3, 1002, 2) if len(list(factors(h))) >= 2]
    with Pool(8) as pool:
        for counts, rows in pool.imap(exhaustive, jobs):
            stats.update(counts)
            early.extend(rows)
    print('Effective composite panel', len(jobs), stats, flush=True)
    cols = 'H N length period count_gcd ranks comparisons trials'.split()
    with (HERE/'early.csv').open('w') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(cols)
        writer.writerows(early)
    sampled = previous()
    print('Archived composite sample', sampled)
    with (HERE/'panels.csv').open('w') as f:
        writer = csv.DictWriter(f, ['panel']+sorted(stats), lineterminator='\n')
        writer.writeheader()
        writer.writerow(dict(panel='through_1001', **stats))
        writer.writerow(dict(panel='archived_sample', **sampled))
    for row in csv.DictReader((HERE.parent/'closure'/'retries.csv').read_text().splitlines()):
        for prefix, key in [('initial_N','weight_period'), ('second_N','second_weight_period')]:
            assert measure(int(row['H']), int(row[prefix]))[1] == int(row[key])


if __name__ == '__main__':
    main()
