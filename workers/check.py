"""Recheck exact frequencies, table entries, schedules, and checksums."""
import os
from run import ROOT,compile_engine,results
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
sys.path.insert(0,str(ROOT.parent/'gaps'))
from small import sample


def small(sanitize):
    cases=list(sample())+[(521,65537,1,'SS'),(127,65537,1,'SS'),
                          (8209,8329,1,'SS'),(2053,4099,1,'SS')]
    assert len(cases)==68
    lines=''.join(f'{i} 10 {p} {q} {kind} {n} 0 0\n'
                  for i,(p,q,n,kind) in enumerate(cases))
    with TemporaryDirectory() as tmp:
        exe=compile_engine(Path(tmp),ROOT/'validate.cpp',sanitize)
        subprocess.run([exe],input=lines,text=True,check=True,
                       env=dict(os.environ,OMP_DYNAMIC='FALSE',OMP_NUM_THREADS='5'))


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--sanitize'])
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','methods.sha256'],cwd=ROOT,check=True)
    import diagnostics
    import balance
    subprocess.run(['sha256sum','--quiet','-c','diagnostic-plan.sha256','diagnostic-methods.sha256',
                    'balance-plan.sha256','balance-methods.sha256'],cwd=ROOT,check=True)
    results()
    diagnostics.audit(ROOT)
    balance.audit(ROOT)
    small('--sanitize' in sys.argv)
