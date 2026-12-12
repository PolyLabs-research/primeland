"""Scan fixed square primes and compare every one-prime extension in the panel."""
from collections import defaultdict
from itertools import combinations
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from symmetry import ROOT, save, verify_exception
from periods import primitive, word


def jobs():
    primes = [i for i in range(5, 504, 2) if all(i%t for t in range(3, i, 2))]
    return {(p, prod(qs)): qs for p in (5, 7, 11, 13) for size in range(5)
            for qs in combinations([q for q in primes if q != p and (size==1 or q<=43)], size)
            if prod(qs) <= 20000}


def main():
    assert __debug__
    tasks = jobs()
    with TemporaryDirectory() as tmp:
        program = str(Path(tmp)/'fixed')
        run(['g++','-std=c++17','-O3','-fopenmp',str(ROOT/'fixed.cpp'),'-o',program],check=True)
        inputs = ''.join(f'{p} {q}\n' for p,q in sorted(tasks, key=lambda t: -prod(t)))
        lines = run([program], input=inputs, capture_output=True, text=True, check=True).stdout
    records, short, exceptions = {}, {}, []
    for line in lines.splitlines():
        p,q,length,count,witness,*rest = map(int,line.split(','))
        assert (p,q) not in records and len(rest)%2==0
        qs = tasks[p,q]
        size = prod((r-1)//2 for r in qs)
        assert (length,count)==((p+1)//2*size,(p-1)//2*size)
        records[p,q] = length,count,witness
        short[p,q] = dict(zip(rest[::2],rest[1::2]))
        for n,d in short[p,q].items():
            verify_exception(p*q,q,n,length,d)
            exceptions.append([p,q,n,length,d])
        if witness:
            assert all(pow(witness,(r-1)//2,r)==(1 if r==p else r-1) for r in (p,*qs))
            assert primitive(word(p*q,witness))==length
    assert records.keys()==tasks.keys()
    rows, edges = [], []
    totals = defaultdict(lambda:[0]*5)
    for (p,q), qs in sorted(tasks.items()):
        length,count,witness = records[p,q]
        panel = 'extension' if len(qs)==1 and q>43 else 'core'
        child = short[p,q]
        rows.append([panel,p,q,len(qs),length,count,len(child),witness])
        total = totals[panel,len(qs)]
        for i,v in enumerate([1,count,len(child),int(bool(child)),int(bool(witness))]):
            total[i] += v
        for r in qs:
            parent = p*(q//r)
            old = short[p,q//r]
            both = sum(n%parent in old for n in child)
            created = len(child)-both
            lost = len(old)*((r-1)//2)-both
            unchanged = count-both-created-lost
            assert min(both,created,lost,unchanged)>=0
            edges.append([panel,p,q//r,r,unchanged,created,lost,both])
    save('fixed_cases.csv','panel square nonsquare_product added_count length residues early first_full',rows)
    save('fixed_early.csv','square nonsquare_product residue length period',sorted(exceptions))
    save('fixed_steps.csv','panel square old_nonsquare_product added_prime full_to_full full_to_early early_to_full early_to_early',edges)
    for k,v in sorted(totals.items()): print(k,v)
    print('Edges',len(edges),'transitions',list(map(sum,zip(*(e[4:] for e in edges)))))


if __name__ == '__main__':
    main()
