"""Independent checks of every window on non-aligned small examples."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import csv
import io
import numpy as np
from cases import ROOT


def check():
    data=[]
    expected={}
    for i,(p,q,n) in enumerate([(2111,4099,1),(2053,2063,7),(2081,8209,17),
                                (2131,3067,53),(3079,6151,1)]):
        h=p*q
        assert all(r%j for r in (p,q) for j in range(2,int(r**.5)+1))
        def mask(r):
            x=np.arange(r,dtype=np.int64)
            return np.isin((x*x-n)%r,x*x%r)
        a,b=mask(p),mask(q)
        counts=np.empty(h,dtype=np.int32)
        y=np.arange(q+p-1)
        for t in range(p):
            seq=a[(t*q+y)%p]&b[y%q]
            s=np.r_[0,np.cumsum(seq)]
            counts[t*q:(t+1)*q]=s[p:]-s[:-p]
        # The reflected raw windows are identical, including across zero.
        assert np.array_equal(counts,np.roll(counts[::-1],2-p))
        # Both inclusive cutoffs occur on the grid.
        low,high=int(counts.min()),int(counts.max())
        kind=''.join('S' if pow(n,(r-1)//2,r)==1 else 'N' for r in (p,q))
        data.append(f'{i} {10+i%2} {p} {q} {kind} {n} {low} {high}\n')
        expected[i]=(int(np.count_nonzero(counts<=low)),int(np.count_nonzero(counts>=high)))
    with TemporaryDirectory() as work:
        path=Path(work)/'cases'
        path.write_text(''.join(data))
        subprocess.run(['bash','bench.sh','proof_check',str(path)],cwd=ROOT,check=True)
        rows=[]
        for exe in ('test','repeat'):
            text=subprocess.check_output(['bash','bench.sh',exe,str(path)],cwd=ROOT,text=True)
            rows.extend(csv.DictReader(io.StringIO(text)))
        assert len(rows)==len(data)*37
        for r in rows:
            assert (int(r['sparse']),int(r['dense']))==expected[int(r['id'])]
    print('Direct window and reflection checks passed on five small grids.')


if __name__=='__main__':
    check()
