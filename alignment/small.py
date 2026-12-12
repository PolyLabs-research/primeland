"""Slow independent checks of every window, group and tie on small grids."""
from fractions import Fraction
from math import gcd


def reference(i,p,q,n,low,high):
    h=p*q
    budget=p*(q//100)
    def mask(r):
        squares={x*x%r for x in range(r)}
        return [int((x*x-n)%r in squares) for x in range(r)]
    a,b=mask(p),mask(q)
    def counts(offset):
        live=[a[(x+offset)%p]*b[x%q] for x in range(h)]
        live+=live[:p]
        return [sum(live[x:x+p]) for x in range(h)]
    actual=counts(0)
    shifted=counts(p//2)
    def groups(rule):
        if rule=='q':
            for y in range(q):
                yield sum((b+b)[y:y+p]),range(y,h,q)
            return
        B=8 if rule=='eight' else 32
        scores=shifted if rule=='shift' else actual
        for t in range(p):
            for j in range(B):
                l=t*q+j*q//B
                r=t*q+(j+1)*q//B
                value=scores[(l+r-1)//2] if rule=='centre' else Fraction(sum(scores[l:r]),r-l)
                yield value,range(l,r)
    def hit(x,side):
        return actual[x]>=high if side else actual[x]<=low
    out=[i,h,budget]+[sum(hit(x,s) for x in range(h)) for s in (0,1)]
    for rule in ('q','eight','both','shift','centre'):
        entries=list(groups(rule))
        for side in (0,1):
            ranked=sorted(entries,key=lambda entry:entry[0],reverse=side)
            chosen=[x for _,group in ranked for x in group][:budget]
            out.append(sum(hit(x,side) for x in chosen))
    return ','.join(map(str,out))


def small():
    inputs=[]
    expected=[]
    for i,(p,q,n) in enumerate([(103,149,1),(127,233,73),(131,409,37),(157,167,19)]):
        assert gcd(n,p*q)==1
        low,high=p//4-2,p//4+2
        inputs.append(f'{i} 4 {p} {q} test {n} {low} {high}')
        expected.append(reference(i,p,q,n,low,high))
    return '\n'.join(inputs)+'\n','\n'.join(expected)+'\n'
