"""Independent position counts and reconstruction of the two trials."""
from follow import Follow,fresh,observe as observe_fresh,INDEX
from collect import observe,reference,COUNT_FIELDS
from experiment import *
from tempfile import TemporaryDirectory
import csv


@lru_cache(None)
def pattern(r,n):
    # Build every shift of the periodic mask by Python integers. Bit j is
    # the mark at 2j for odd r, or at parity+2j for the even period.
    m=int(r==64 and n%4==1)
    length=r//gcd(2,r)
    squares={x*x%r for x in range(r)}
    period=sum(1<<j for j in range(length) if ((m+2*j)**2-n)%r in squares)
    return period*((1<<(((DEPTH+length-1)//length+1)*length))-1)//((1<<length)-1)


def independent(n,d):
    root=isqrt(n)+1
    root+=int((root%2==1)!=(n%4==1))
    true=(d+n//d)//2
    stop=(true-root)//2+1
    hit=d if stop<=DEPTH else 0
    visits=min(DEPTH,stop)
    def mask(r):
        offset=(root//2)%32 if r==64 else (root*((r+1)//2))%r
        return pattern(r,n%r)>>offset
    base=(1<<visits)-1
    for r in (64,9,5,7,11,13,17,19):
        base&=mask(r)
    remaining=base
    pairs={}
    signs=0
    for j,r in enumerate(PRIMES):
        pairs[r]=mask(r)&base
        remaining&=pairs[r]
        if pow(n,(r-1)//2,r)==1:
            signs+=1<<j
    return [signs,visits,hit,base.bit_count(),remaining.bit_count(),
            *[(pairs[u]&pairs[v]).bit_count() for u,v in PAIRS]]


def check(full):
    integrity()
    subprocess.run(['sha256sum','--quiet','-c','follow.sha256'],cwd=HERE,check=True)
    main=json.loads((HERE/'inputs.json').read_text())
    more=json.loads((HERE/'fresh.json').read_text())
    with (HERE/'counts.csv').open() as f:
        reader=csv.reader(f)
        assert next(reader)==COUNT_FIELDS
        expected=list(reader)
    actual=[]
    samples=0
    with TemporaryDirectory() as tmp:
        eng=Follow(tmp)
        for bits in WIDTHS:
            seen=set()
            for tag in ('A','B'):
                for trial in [0,1]:
                    if trial==0:
                        nums,truth,refs,rules,counts,meta=observe(eng,bits,tag)
                        actual.extend([[str(v) for v in row] for row in counts])
                        assert meta.items()<=main[str(bits)+tag].items()
                    else:
                        nums,truth,refs,rules,meta=observe_fresh(eng,bits,tag)
                        assert meta==more[str(bits)+tag]
                    assert not (set(nums.tolist())&seen)
                    seen.update(nums.tolist())
                    oracle=eng.audit(nums)
                    for i in range(0,len(nums),1 if full else 251):
                        assert independent(int(nums[i]),int(truth[i]))==oracle[i].tolist()
                        samples+=1
                    for m,j in enumerate(INDEX):
                        if m==3: continue
                        assert np.array_equal(eng.run(nums,m,rules[j]),refs[j])
                    for j in range(6):
                        assert np.array_equal(Engine.run(eng,nums,j,rules[j]),refs[j])
            print(bits,len(seen),'distinct held-out products verified')
    assert actual==expected
    print(samples,'independent position checks passed')


if __name__=='__main__':
    check('--full' in sys.argv)
