"""Rebuild the tables with Python 3.10+, optionally regenerating the raw counts."""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
from subprocess import check_output,run
from tempfile import TemporaryDirectory

from cases import jobs,ROOT
from follow import follow
from locations import locations
from analyse import compute,width_p
from capture import summarise
from verify import census,small,laws


def lines(rows):
    return ''.join(' '.join(map(str,row))+'\n' for row in rows)


def check():
    assert __debug__
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true',help='Repeat all C++ scans and the independent replay')
    args=parser.parse_args()
    os.chdir(ROOT)
    for file in ('plan.sha256','follow.sha256','locate.sha256'):
        for entry in Path(file).read_text().splitlines():
            digest,name=entry.split()
            assert digest==hashlib.sha256(Path(name).read_bytes()).hexdigest()
    main,fresh,loc=lines(jobs()),lines(follow()),lines(locations())
    for name,data in [('inputs',main),('fresh',fresh),('locations',loc)]:
        assert data==Path(name+'.txt').read_text()
    primary,second,complete=[gzip.decompress(Path(file+'.txt.gz').read_bytes()).decode()
                             for file in ('main','fresh_counts','census_counts')]
    hits=Path('located.txt').read_text()
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        if args.full:
            os.environ.setdefault('OMP_NUM_THREADS','12')
            def build(name):
                binary=root/name
                run(['g++','-std=c++17','-O3','-fopenmp','-march=native','-Wall','-Wextra',
                     name+'.cpp','-o',binary],check=True)
                return binary
            counts=build('counts')
            subset=lines((r[0],r[3],r[4],r[6]) for r in follow() if r[2]<=10)
            for task,data,answer in [('counts',main,primary),('counts',fresh,second),
                                     ('audit',subset,complete),('locate',loc,hits),('replay',loc,hits)]:
                binary=counts if task=='counts' else build(task)
                assert check_output([binary],input=data,text=True)==answer
                print(task,'regenerated',len(data.splitlines()),'grid results',flush=True)
        laws()
        small(primary.splitlines())
        compute(primary.splitlines(),root)
        width_p(second.splitlines(),root)
        census(second.splitlines(),complete.splitlines(),root)
        summarise(hits.splitlines(),root)
        for f in root.glob('*.csv'):
            assert f.read_bytes()==(ROOT/f.name).read_bytes(),f.name
    print('Inputs, controls and every CSV verified.')


if __name__=='__main__':
    check()
