"""Follow-up on distinct prime pairs, after viewing initial timings."""
from cases import next_prime, panel
from math import isqrt
from random import Random

def extra():
    used = {(p,q) for _,_,p,q,_,_ in panel()}
    rng = Random(665028)
    for shape,e,count in [('balanced',9,8),('balanced',10,4),('fixed11',6,8)]:
        for i in range(count):
            base = 10**e
            p = 11 if shape=='fixed11' else next_prime(isqrt(base)*(61+3*i)//100,[3,7,5,3][i%4])
            q = next_prime(base//p,[3,5,3,7][i%4])
            while (p,q) in used:
                q = next_prime(q+1,q%8)
            used.add((p,q))
            for kind,s,t in [('SS',1,1),('SN',1,-1),('NS',-1,1)]:
                while True:
                    n=rng.randrange(2,p*q)
                    if pow(n,(p-1)//2,p)==s%p and pow(n,(q-1)//2,q)==t%q:
                        break
                yield shape,e,p,q,kind,n

if __name__ == '__main__':
    for row in extra():
        print(*row)
