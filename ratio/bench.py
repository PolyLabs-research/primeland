"""Add timing probes to throwaway copies of the two published search loops."""
import os
from pathlib import Path
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parent
PREV=ROOT.parent/'scale'


def insert(source,before,after):
    assert source.count(before)==1
    return source.replace(before,after)


def benchmark(inputs,output):
    with tempfile.TemporaryDirectory() as work:
        work=Path(work)
        s=(PREV/'vector.hpp').read_text()
        mark='    // The unused bits'
        (work/'reference.hpp').write_text(insert(s,mark,'    split=Clock::now();\n'+mark))
        s=(PREV/'packed.hpp').read_text()
        mark='    #pragma omp parallel reduction(+:clear,sparse,dense,whole)'
        s=insert(s,mark,'    split=Clock::now();\n    I remaining=0;\n'+mark[:-1]+',remaining)')
        mark='                }else if constexpr(refine){'
        s=insert(s,mark,mark+'\n                    remaining+=y1-y0;')
        mark='    return {clear,sparse,dense,whole};'
        (work/'blocks.hpp').write_text(insert(s,mark,'    fallback=remaining;\n'+mark))
        exe=work/'bench'
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-Wall','-Wextra','-fopenmp',
                        '-I',str(PREV),'-I',str(work),str(ROOT/'bench.cpp'),'-o',str(exe)],check=True)
        env=dict(os.environ,OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true')
        env.setdefault('OMP_NUM_THREADS','16')
        env.setdefault('OMP_PLACES','{0}:16:1')
        with inputs.open() as f,output.open('x') as g:
            subprocess.run([str(exe)],env=env,stdin=f,stdout=g,check=True)


if __name__=='__main__':
    benchmark(ROOT/'inputs.txt',Path('ratio-times.csv'))
