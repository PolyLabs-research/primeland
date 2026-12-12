"""Simplify the LCM and verify constructive lower bounds for infinite subfamilies."""
from periods import ROOT,factor,local,word,primitive,min_base,digits,save
import math,csv,json

def closed(m):
    a=[]; b=[]; f=1
    for p,e in factor(m):
        if p==3 and e<=2:
            f=2
            continue
        x,_=local(p,e,True)
        y=(p-1)//2
        assert math.gcd(x,y)==1
        a.append(x);b.append(y)
    return f*math.prod(a)*math.prod(b)//math.gcd(*b) if b else 1

def family_witnesses():
    examples=[]
    for p in range(3,2001,2):
        if list(factor(p))!=[(p,1)]:continue
        h=p
        while h<=100000:
            for flat in ([1,3,9] if p>3 else [1]):
                m=flat*h
                a=1 if flat!=9 else next(i for i in [1,2,4] if 2*i%9 in (h%9,-h%9))
                n=a*a%m
                w=word(m,n)
                d=primitive(w)
                assert d==closed(m),(m,a,d,closed(m))
                y=z=None
                if flat>1:
                    y=next(i for i in (h-a,h+a) if (i*i-n)%m==0)
                    assert a<y<m/2
                    assert sum(1 for i in (h-a,h+a) if (i*i-n)%m==0)==1
                    z=next(i for i in range(y+1,m-y) if (i*i-n)%m in squares(m))
                    assert (z*z-n)%m
                    assert all((i*i-n)%m not in squares(m) for i in range(a))
                examples.append(dict(prime=p,power=h,flat=flat,modulus=m,residue=n,period=d,second_root=y,interior=z))
            h*=p
    save('construction.csv',examples)
    return len(examples)

from functools import lru_cache
@lru_cache(maxsize=1)
def squares(m):return {i*i%m for i in range(m)}

if __name__=='__main__':
    with (ROOT/'bounds.csv').open() as f:
        results={int(row['modulus']):int(row['lower']) for row in csv.DictReader(f)}
    assert all(closed(m)==v for m,v in results.items())
    pairs=[(m,3*m) for m in results if m%9 in [3,6] and 3*m in results]
    assert all(results[i]==results[j] for i,j in pairs)
    families=family_witnesses()
    report=dict(verified_closed=len(results),three_to_nine_pairs=len(pairs),construction_tests=families)
    (ROOT/'law.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
