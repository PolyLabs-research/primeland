"""Exact finite sums, followed by normalisation in Python."""
from subprocess import check_output
from math import sqrt, gcd
from report import save


def brute(p,q,n):
    h=p*q
    word=[0]*h
    for a in range(1,h):
        if gcd(a,h)==1:
            word[(a+n*pow(a,-1,h))*((h+1)//2)%h]+=1
    m=c=mm=cc=mc=0
    for i in range(h):
        w=[word[(j+i)%h] for j in range(64)]
        u,v=sum(w),sum(t>0 for t in w)
        m+=u
        c+=v
        mm+=u*u
        cc+=v*v
        mc+=u*v
    return [m,c,mm,cc,mc]


def collect(binary,rows,out):
    test=[(p,q,n) for p,q in [(5,7),(7,11),(11,13)] for n in range(1,p*q) if gcd(n,p*q)==1]
    cases=[r for r in rows if r[7:9]==['raw','64']]
    jobs=test+[(p,q,int(n)) for i,shape,e,p,q,kind,n,*_ in cases]
    data=''.join(f'{p} {q} {n}\n' for p,q,n in jobs)
    counts=[list(map(int,line.split())) for line in check_output([binary],input=data,text=True).splitlines()]
    assert len(jobs)==len(counts)
    for j,job in enumerate(test):
        assert brute(*job)==counts[j]
    output=[]
    for row,values in zip(cases,counts[len(test):]):
        i,shape,e,p,q,kind,n=row[:7]
        m,c,mm,cc,mc=values
        # Sum over all starts is known from the global frequency, independently of order.
        h=p*q
        assert m==64*(p-1)*(q-1) and c==64*row[11]
        vm,vc,cov=h*mm-m*m,h*cc-c*c,h*mc-m*c
        assert vm>0 and vc>0 and 0<=cov*cov<=vm*vc
        # Normalised RMS error in predicting mass from count times the cycle mean.
        err=c*c*mm+m*m*cc-2*m*c*mc
        assert err>=0
        # Expected mass variance for sampling 64 distinct raw cells uniformly.
        sumsq=(2*(p-1)-(2 if kind[0]=='S' else 0))*(2*(q-1)-(2 if kind[1]=='S' else 0))
        shuffle=64*(h-64)*(h*sumsq-(m//64)**2)/(h-1)
        output.append([i,shape,e,kind,*values,sqrt(shuffle)/m,vm/shuffle,sqrt(vm)/m,sqrt(vc)/c,
                       cov**2/(vm*vc),sqrt(err*h)/(m*c)])
    save(out/'moments.csv','id shape exponent class sum_mass sum_count sum_mass2 sum_count2 '
         'sum_mass_count shuffle_cv variance_ratio mass_cv count_cv r_squared relative_rms_error',output)
    print(len(test),'moment checks and',len(output),'complete cyclic summaries')
