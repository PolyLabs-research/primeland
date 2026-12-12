"""Full ordered-pair constructions for boundary cases and randomly placed windows."""
from collections import Counter
from itertools import combinations
from math import gcd
from random import Random
from subprocess import check_output


def reference(word, points, mode, start, width):
    if not width:
        return (-1,0,0,0,0)
    if mode=='rank':
        a=start%len(points)
        turns,b=divmod(a+width-1,len(points))
        start=points[a]
        width=turns*len(word)+points[b]-start+1
    start%=len(word)
    turns,rest=divmod(width,len(word))
    whole=Counter(word)
    tail=Counter((word+word)[start:start+rest])
    return (start,width,*(turns*whole[w]+tail[w] for w in (1,2,4)))


def check(bench,query):
    rng=Random(20261212)
    tests,expected=[],[]
    primes=[5,7,11,13,17,19,23,29,31,37,41]
    for p,q in combinations(primes,2):
        h=p*q
        units=[(x,pow(x,-1,h)) for x in range(1,h) if gcd(x,h)==1]
        for n,_ in (units if h<=143 else rng.sample(units,5)):
            word=[0]*h
            for a,v in units:
                word[(a+n*v)*((h+1)//2)%h]+=1
            points=[x for x,w in enumerate(word) if w]
            for mode,period in [('raw',h),('rank',len(points))]:
                cases=[(0,0),(0,1),(period-1,1),(0,period),(period-1,3),
                       (period//2,period-1),(period+2,3*period+7),
                       (10**15,10**15),(rng.randrange(period),rng.randrange(2*period))]
                if h==35:
                    cases.extend((j,1) for j in range(period))
                for start,width in cases:
                    tests.append(f'sm 0 {p} {q} any {n} {mode} case {width} {start}\n')
                    expected.append((len(points),*reference(word,points,mode,start,width)))
    result=check_output([bench],input=''.join(tests),text=True).splitlines()
    assert len(result)==len(tests)
    for i,row in enumerate(result):
        assert tuple(map(int,row.split()))==(i,*expected[i]),tests[i]
    assert 'Total mass  16' in check_output([query,'77','1','rank','22','7'],text=True)
    print(len(tests),'boundary and small windows checked')
