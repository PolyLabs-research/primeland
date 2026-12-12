"""Inspect all retry cases at full resolution, with no binary packing."""
from math import gcd
from pathlib import Path
import csv
import gzip


def period(word):
    return next(i for i in range(1, len(word)+1)
                if len(word) % i == 0 and word[:i]*(len(word)//i) == word)


def check(h, n, length):
    w = [0]*h
    for u in range(h):
        if gcd(u, h) == 1:
            v = n*pow(u, -1, h) % h
            w[(u+v)*pow(2, -1, h) % h] += 1
    w = list(filter(bool, w))
    assert len(w) == length
    twos = [v & -v for v in w]
    least = min(twos)
    return period([v == least for v in twos]), period(w)


def main():
    root = Path(__file__).resolve().parent
    with gzip.open(root/'witnesses.txt.gz', 'rt') as data, (root/'retries.csv').open('w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['H','Q','L','initial_N','marker_period','weight_period','second_N',
                         'second_marker_period','second_weight_period'])
        for line in data:
            h, q, retry, length, _ = map(int, line.split())
            if not retry:
                continue
            assert q in (1, 7)  # 3 is the least positive nonsquare modulo 7.
            n = next(x for x in range(h) if x % (h//q) == 1 and x % q == 3 % q)
            first = check(h, n, length)
            second = check(h, 4*n % h, length)
            assert first[0] < length and second == (length, length)
            writer.writerow([h, q, length, n, *first, 4*n % h, *second])


if __name__ == '__main__':
    main()
