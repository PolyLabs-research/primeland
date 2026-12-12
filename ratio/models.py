"""Expected fraction of starts checked in pieces straddling either cutoff."""
from itertools import combinations
from math import fsum
import csv
import io
import numpy as np
from cases import jobs
from laws import condition,hypergeom


def cross(p,eligible,w,pool,success,need):
    # Among w changed offsets, Y are eligible. Given Y, sample that
    # many incoming bits without replacement. Average Pr(hits >= need).
    if need>min(w,eligible,success):
        return 0.
    start,mass=hypergeom(p,eligible,w)
    limit=min(start+len(mass)-1,pool)
    if limit<need:
        return 0.
    # Probability that the need-th success arrives on draw k.
    arrival=1.
    for j in range(need):
        arrival*=(success-j)/(pool-j)
    cdf=0.
    prob=0.
    for k in range(need,limit+1):
        cdf+=arrival
        if k>=start:
            prob+=mass[k-start]*cdf
        if k<limit:
            arrival*=k*(pool-success-k+need)/((k-need+1)*(pool-k))
    return prob


def shuffled(p,q,a,b,low,high,width=64):
    # The p offsets and the incoming positions are distinct within q.
    assert q>=p+width and p>=width and high-low>width
    start,pmf=hypergeom(q,b,a)
    def piece(w):
        ans=0.
        for t in (low,high-1):
            for x in range(max(start,t-w+1),min(start+len(pmf),t+w+1)):
                if x>t:
                    chance=cross(p,x,w,q-a,q-a-b+x,x-t)
                else:
                    chance=cross(p,a-x,w,q-a,b-x,t-x+1)
                ans+=pmf[x-start]*chance
        return ans
    n,r=divmod(q,width)
    return (n*width*piece(width)+(r*piece(r) if r else 0))/q


def real_q(p,a,mask,low,high,width=64,subdivide=False):
    # Lower and upper counts are intersections with nested q masks.
    # The p mask is a uniform subset of size a.
    q=len(mask)
    assert p>=width and (subdivide or high-low>width)
    y=np.arange(0,q,width)
    size=np.minimum(width,q-y)
    loop=np.concatenate([mask,mask[:p]])
    prefix=np.concatenate([[0],np.cumsum(loop)])
    v=prefix[y+p]-prefix[y]
    delta=loop[p:p+q]-loop[:q]
    lo=v-np.add.reduceat(delta<0,y)
    hi=v+np.add.reduceat(delta>0,y)
    assert lo.min()>=0 and hi.max()<=p
    sparse=condition(p,a,low,False)
    dense=condition(p,a,high,True)
    if subdivide:
        # X_high-X_low <= hi-lo for every p mask. The two tests
        # for possible extreme starts are thus mutually exclusive.
        assert max(hi-lo)<high-low
        left=np.bincount(lo,weights=size,minlength=p+1)
        right=np.bincount(hi,weights=size,minlength=p+1)
        return fsum(left[i]*sparse(i)+right[i]*dense(i) for i in np.flatnonzero(left+right))/q
    # Aggregate equal draw sizes before evaluating the two CDF differences.
    weights=np.bincount(lo,weights=size,minlength=p+1)-np.bincount(hi,weights=size,minlength=p+1)
    return fsum(weights[i]*(sparse(i)-dense(i)) for i in np.flatnonzero(weights))/q


def brute():
    # Compare probabilities with full enumeration of masks. Include
    # partially filled pieces and test each fixed q mask separately.
    for p,q,a,b,lo,hi,w in [(5,8,3,4,0,3,2),(6,9,4,4,1,4,2),
                            (7,10,4,6,0,4,3),(7,11,5,6,1,5,3)]:
        total=0
        trials=0
        for allowed in combinations(range(q),b):
            mask=np.array([int(j in allowed) for j in range(q)],dtype=np.int8)
            expected=real_q(p,a,mask,lo,hi,w)
            ref=real_q(p,a,mask,lo,hi,w,True)
            sub=0
            count=0
            n=0
            for selected in combinations(range(p),a):
                for y in range(0,q,w):
                    length=min(w,q-y)
                    x=sum(int(mask[(y+i)%q]) for i in selected)
                    changes=[int(mask[(y+i+p)%q])-int(mask[(y+i)%q]) for i in selected if i<length]
                    left=x+sum(min(0,v) for v in changes)
                    right=x+sum(max(0,v) for v in changes)
                    if left<=lo or right>=hi:
                        sub+=length
                    if left<=lo<right or left<hi<=right:
                        count+=length
                    n+=length
            assert abs(sub/n-ref)<1e-12
            assert abs(count/n-expected)<1e-12
            total+=count
            trials+=n
        assert abs(total/trials-shuffled(p,q,a,b,lo,hi,w))<1e-12


def predictions(cases):
    f=io.StringIO()
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow(['id','both_shuffled_ppm','keep_q_ppm','keep_q_512_ppm'])
    for i,e,p,q,kind,n,low,high in sorted(cases):
        a,b=((r+(1 if s=='S' else -1))//2 for r,s in zip((p,q),kind))
        square=np.arange(q,dtype=np.int64)**2%q
        residues=np.zeros(q,dtype=np.int8)
        residues[square]=1
        mask=residues[(square-n%q)%q]
        assert mask.sum()==b
        both=shuffled(p,q,a,b,low,high)
        keep=real_q(p,a,mask,low,high)
        sub=real_q(p,a,mask,low,high,512,True)
        writer.writerow([i,f'{1e6*both:.8f}',f'{1e6*keep:.8f}',f'{1e6*sub:.8f}'])
    return f.getvalue()


if __name__=='__main__':
    brute()
    print(predictions(jobs()),end='')
