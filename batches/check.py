"""Verify saved panels, edge cases and histogram boundary logic."""
from measure import ROOT, GAPS, compile_engine, run
from follow import run as follow
import subprocess
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0,str(GAPS))
from small import sample


def small(sanitize):
    with TemporaryDirectory() as tmp:
        exe=compile_engine(Path(tmp),'check.cpp',sanitize)
        cases=list(sample())+[(521,65537,1,'SS'),(127,65537,1,'SS')]
        assert len(cases)==66
        lines=''.join(f'{i} 10 {p} {q} {kind} {n} 0 0\n'
                      for i,(p,q,n,kind) in enumerate(cases))
        env=dict(os.environ,OMP_DYNAMIC='FALSE',OMP_NUM_THREADS='5')
        subprocess.run([exe],input=lines,text=True,check=True,env=env)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--sanitize'])
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','methods.sha256',
                    'follow.sha256','follow-methods.sha256'],cwd=ROOT,check=True)
    run()
    follow()
    small('--sanitize' in sys.argv)
