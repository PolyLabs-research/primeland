"""Regenerate exact integer tables, refusing to overwrite different results."""
from design import HERE,FIELDS,design,CUTS
import csv, io, os, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory


def compile_cpp(tmp,sanitize=False):
    path=Path(tmp)/'pair'
    opt=['-O3','-march=native'] if not sanitize else [
        '-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all','-no-pie']
    subprocess.run(['g++','-Wall','-Wextra','-Wno-return-type','-fopenmp',
                    '-std=c++17',*opt,HERE/'pair.cpp','-o',path],check=True)
    return path


def execute(exe,rows):
    env=dict(os.environ,OMP_DYNAMIC='FALSE')
    env.setdefault('OMP_NUM_THREADS','16')
    inputs=''.join(f'{p} {q}\n' for p,q,_,_ in rows)
    raw=subprocess.check_output([exe],input=inputs,text=True,env=env)
    for meta,line in zip(rows,raw.splitlines(),strict=True):
        p,q,*numbers=map(int,line.split())
        assert (p,q)==meta[:2] and len(numbers)==1+len(CUTS)
        yield [*meta,*numbers]


def integrity(*names):
    subprocess.run(['sha256sum','--quiet','-c',*names],cwd=HERE,check=True)


def create(exe,name,rows):
    stream=io.StringIO()
    out=csv.writer(stream,lineterminator='\n')
    out.writerow(FIELDS)
    out.writerows(execute(exe,rows))
    data=stream.getvalue().encode()
    path=HERE/(name+'.csv')
    if path.exists():
        assert path.read_bytes()==data
        print('Reproduced',name,len(rows),flush=True)
    else:
        with path.open('xb') as f:
            f.write(data)
        print('Generated',name,len(rows),flush=True)


if __name__=='__main__':
    sets=design()
    integrity('plan.sha256')
    with TemporaryDirectory() as tmp:
        exe=compile_cpp(tmp)
        for name in sys.argv[1:] or sets:
            if name!='map':
                integrity('rules.sha256')
            create(exe,name,sets[name])
