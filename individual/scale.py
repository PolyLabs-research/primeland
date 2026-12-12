"""Two-prime examples. Cross-check the rank calculation by counting rows x=a+pj."""
import csv
from itertools import islice
from pathlib import Path
from ranks import factors, measure, local


def eligible(lo):
    for n in range(lo+(3-lo) % 8, 2*lo, 8):
        if list(factors(n)) == [(n, n)]:
            yield n


def support(p):
    # Products are 1. Reconstruct by ordered pairs instead of testing squares.
    return {(a+pow(a, -1, p))*((p+1)//2) % p for a in range(1, p)}


def verify(p, q, points):
    # For x=a+p*j the second coordinate is b. Then j=(b-a)/p mod q.
    inv = pow(p, -1, q)
    left = support(p)
    right = support(q)
    prefix = [0]*(q+1)
    for b in right:
        prefix[b*inv % q+1] = 1
    for i in range(q):
        prefix[i+1] += prefix[i]

    def rank(z):
        result = 0
        for a in left:
            limit = (z-a+p-1)//p
            start = a*inv % q
            end = start+limit
            result += prefix[min(end,q)]-prefix[start] + prefix[max(end-q,0)]
        return result

    assert len(left)*len(right) == (p+1)*(q+1)//4
    for x, expected in points.items():
        assert x*x % (p*q) == 1 and rank(x) == expected


def main():
    assert __debug__
    with Path(__file__).with_name('scale.csv').open('w') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow('p q H length x y rank_x rank_y expected_gap actual_gap'.split())
        for lo in (100, 1000, 10000, 100000, 1000000):
            p, q = islice(eligible(lo), 2)
            trace = []
            length, period, g, queries, _, _ = measure(p*q, 1, trace)
            assert g == 4 and period == length and length == (p+1)*(q+1)//4
            assert queries == 2
            (k, w, x, y, a, b), = trace
            assert (k,w)==(2,1) and b-a != length//2
            roots = sorted((u+(v-u)*pow(p,-1,q)*p) % (p*q)
                           for u in (1,-1) for v in (1,-1))
            assert [x,y] == roots[::2]
            verify(p, q, {x:a, y:b})
            writer.writerow([p,q,p*q,length,x,y,a,b,length//2,b-a])
            local.cache_clear()


if __name__ == '__main__':
    main()
