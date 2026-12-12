"""Audit selection, forecasts and both experiments, and exercise the proof identities."""
import sys
from fractions import Fraction
import verify
import report
import reference
import identities


def binary_masks():
    def profiles(r):
        low=(1<<r)-1
        for mask in range(1<<r):
            n=mask.bit_count()
            yield [(r-1)*(mask & (((mask<<d)&low)|(mask>>(r-d)))).bit_count()-n*(n-1)
                   for d in range(1,r)]
    count=0
    for p,q in [(3,5),(5,7),(5,11),(7,11)]:
        a,b=list(profiles(p)),list(profiles(q))
        total=sumsq=0
        for x in a:
            coeff=[(p-d)*u for d,u in enumerate(x,1)]
            for y in b:
                v=sum(s*t for s,t in zip(coeff,y))
                total+=v
                sumsq+=v*v
        count+=len(a)*len(b)
        assert total==0
        ms=Fraction(4*sumsq,len(a)*len(b)*(p*q*(p-1)*(q-1))**2)
        assert ms==reference.squared(p,q)
    print(count,'binary mask pairs checked exhaustively')


if __name__=='__main__':
    assert all(x in ['--sanitize','--large'] for x in sys.argv[1:])
    report.report(report.load())
    reference.verify()
    reference.check(report.HERE)
    verify.design_check()
    verify.tiny('--sanitize' in sys.argv)
    identities.check()
    binary_masks()
    if '--large' in sys.argv:
        verify.earlier()
