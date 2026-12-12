"""Reproduce the affine census, verify profiles and reconstruct small histograms."""
from collections import Counter
from csv import DictReader
from math import gcd
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent


def mask(r, n):
    squares = {i*i % r for i in range(r)}
    return [int((i*i-n) % r in squares) for i in range(r)]


def rotations(seq):
    return {seq[i:]+seq[:i] for i in range(len(seq))}


def small(p, q, n):
    a, b = mask(p, n), mask(q, n)
    h = p*q
    raw = [a[x % p]*b[x % q] for x in range(h)]
    raw += raw[:p-1]
    x = [sum(raw[i:i+p]) for i in range(h)]
    delta = [b[(i+p) % q]-b[i] for i in range(q)]
    d = sum(map(abs, delta))
    # Walk just the changes on the half-cycle from the fixed start to
    # the fixed edge. Interior runs have a disjoint reflected partner.
    centre = (1-p)//2
    half = h//2
    changes = [j for j in range(half) if a[(centre+j) % p] and delta[(centre+j) % q]]
    assert 2*len(changes) == sum(a)*d
    counts = Counter()
    left = 0
    value = x[centre]
    for right in changes+[half]:
        counts[value] += 2*(right-left+1) - int(left == 0)
        value += delta[(centre+right) % q]
        left = right+1
    assert counts == Counter(x)
    # Form complete profiles by direct windows, independently group local
    # words, then check which equivalences survive shifts and reflection.
    def key(v):
        return min(rotations(v) | rotations(v[::-1]))
    profiles = set()
    words = set()
    length = (p+1)//2
    tags = set()
    for j in range(q):
        vals = tuple(x[j+q*t] for t in range(p))
        # t advances by q modulo p. It generates the same cyclic rotations.
        profiles.add(key(vals))
        word = tuple((b+b)[j:j+p])
        words.add(key(word))
        tags.add(word[:length])
    assert len(profiles) == len(words) <= d//2+1
    certified = len(tags) == q
    if certified:
        assert len(profiles) == d//2+1
    return certified, len(profiles) < d//2+1


def rows(name):
    with (ROOT/name).open() as f:
        return [{k:int(v) for k,v in row.items()} for row in DictReader(f)]


def verify():
    run(['sha256sum','--quiet','-c','plan.sha256'], cwd=ROOT, check=True)
    with TemporaryDirectory() as temp:
        for source, jobs in [('scan', [('scan', None), ('wider', None)]),
                             ('profiles', [('profiles','inputs'),('repeat','repeat')])]:
            exe = Path(temp)/source
            run(['g++','-std=c++17','-Wall','-Wextra','-O3',ROOT/(source+'.cpp'),'-o',exe],
                check=True)
            for output, data in jobs:
                inp = (ROOT.parent/'stretches'/(data+'.txt')).read_bytes() if data else b''
                args = [exe, 'extra'] if output=='wider' else [exe]
                assert check_output(args, input=inp) == (ROOT/(output+'.csv')).read_bytes()
    census = rows('scan.csv')
    pairs = [(r['p'],r['q']) for r in census if r['width']==1]
    primes = [r for r in range(3,84,2) if all(r%i for i in range(2,r))]
    assert pairs == [(p,q) for p in primes for q in primes if p<q and p*q<=250]
    assert [(r['p'],r['q'],r['width']) for r in census] == [
        (p,q,w) for p,q in pairs for w in range(1,p+1)]
    for r in census:
        p,q,w = r['p'],r['q'],r['width']
        h,phi = p*q,(p-1)*(q-1)
        assert r['products']==phi and r['permutations_per_pair']==h*phi
        assert r['self_tests']==h*phi**2 and r['self_hits']==phi*(4 if w==1 else 2)
        assert r['unexpected_self']==r['other_hits']==0
        assert r['other_tests']==(h*phi**2*(phi-1) if h<=100 and w==p else 0)
    print('Affine comparisons:',sum(r['self_tests']+r['other_tests'] for r in census))
    wider = rows('wider.csv')
    assert [(r['p'],r['q'],r['width']) for r in wider] == [
        (p,q,w) for p,q in pairs if p*q<=100 for w in range(1,p*q)]
    for r in wider:
        p,q,w = r['p'],r['q'],r['width']
        h,phi = p*q,(p-1)*(q-1)
        boundary = w in (1,h-1)
        assert r['unexpected_self']==0 and r['self_hits']==phi*(4 if boundary else 2)
        assert r['self_tests']==h*phi**2 and r['other_tests']==h*phi**2*(phi-1)
        assert r['other_hits']==(phi*(phi-4) if boundary else 0)
    print('Full-width comparisons (overlap with first test):',
          sum(r['self_tests']+r['other_tests'] for r in wider))
    examples = [(p,q,n) for p,q in pairs for n in range(1,p*q) if gcd(n,p*q)==1]
    examples += [(p,q,n) for p,q in [(19,23),(29,43),(47,53),(61,83)]
                 for n in range(1,33) if gcd(n,p*q)==1]
    checks = [small(*case) for case in examples]
    print('Histograms:',len(checks),'certified profiles:',sum(c for c,_ in checks),
          'extra profile matches:',sum(m for _,m in checks))
    assert any(c for c,_ in checks) and any(m for _,m in checks)
    big = rows('profiles.csv')+rows('repeat.csv')
    assert len(big)==72
    for r in big:
        p,q,d,A = r['p'],r['q'],r['cut_columns'],r['allowed_p']
        assert r['distinct_words']==q and p>=128 and d%2==0 and r['starts']==p*q
        assert r['profiles']==d//2+1 and r['profile_entries']==p*d//2+1
        assert r['constant_runs']==A*d and r['run_representatives']==A*d//2+1
    for k in ('starts','q','profiles','profile_entries','constant_runs','run_representatives'):
        print(k,sum(r[k] for r in big))


if __name__ == '__main__':
    verify()
