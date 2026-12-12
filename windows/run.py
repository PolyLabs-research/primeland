"""Check archived measurements, or run a new timing pass in a fresh directory."""
import argparse
from pathlib import Path
import os
import gzip
from subprocess import run,check_output
from tempfile import TemporaryDirectory
from cases import ROOT, panel
from small import check
from moments import collect
from report import answers,bounds,save,timing


def tables(rows,out):
    save(out/'windows.csv','id shape exponent p q class N mode size k start L raw_start span '
         'zero one two four mass density abs_relative_mass_deviation',rows)
    save(out/'bounds.csv','id shape exponent class L exceptional clean_floor clean_share_floor '
         'mad_floor mad_ceiling',bounds(rows))


def main():
    assert __debug__
    parser=argparse.ArgumentParser()
    parser.add_argument('--time',type=Path,metavar='NEW_DIRECTORY')
    parser.add_argument('--cpu',type=int,default=min(os.sched_getaffinity(0)))
    args=parser.parse_args()
    os.sched_setaffinity(0,{args.cpu})
    if args.time:
        args.time=args.time.absolute()
        args.time.mkdir(parents=True,exist_ok=False)
    os.chdir(ROOT)
    run(['sha256sum','-c','plan.sha256'],check=True)
    data=''.join(' '.join(map(str,row))+'\n' for row in panel())
    assert data==Path('inputs.txt').read_text()
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        bench,audit,query,moments=[folder/name for name in ('bench','audit','query','moments')]
        for file in (bench,audit,query,moments):
            run(['g++','-std=c++17','-O3','-march=native','-Wall','-Wextra',
                 file.name+'.cpp','-o',file],check=True)
        check(bench,query)
        rows=answers(data,bench,audit)
        if args.time:
            collect(moments,rows,args.time)
            tables(rows,args.time)
            raw=check_output([bench,'time'],input=data.encode())
            archive=args.time/'times.txt.gz'
            archive.write_bytes(gzip.compress(raw,mtime=0))
            timing(rows,archive,args.time)
        else:
            out=folder/'results'
            out.mkdir()
            collect(moments,rows,out)
            tables(rows,out)
            timing(rows,'times.txt.gz',out)
            timing(rows,'repeat.txt.gz',out,'repeat_')
            for file in out.iterdir():
                assert file.read_bytes()==(ROOT/file.name).read_bytes(),file.name
            print('All answers, bounds and both timing summaries reproduced.')


if __name__=='__main__':
    main()
