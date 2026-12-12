"""Re-time into an empty directory without replacing the study or its hashes."""
import argparse
from pathlib import Path
import collect
import follow
import scores
import csv
from experiment import HERE,integrity


def repeat(path):
    integrity()
    path=path.resolve()
    path.mkdir(parents=True,exist_ok=True)
    if any(path.iterdir()):
        raise SystemExit('Choose a new or empty output directory.')
    # Keep code, fitted decisions and hashes in the original directory.
    # Only redirect output tables and reads of the new measurements.
    def write(name,headers,rows):
        with (path/name).open('x') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(headers)
            w.writerows(rows)
    save=collect.save
    def record(p,obj):
        save(path/p.name,obj)
    for module in [collect,follow]:
        module.write=write
        module.save=record
    collect.run()
    follow.run()
    scores.HERE=path
    with (path/'scores.csv').open('x') as f:
        csv.writer(f,lineterminator='\n').writerows(scores.report())
    for file in ['counts.csv','fresh.json']:
        assert (path/file).read_bytes()==(HERE/file).read_bytes()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('directory',type=Path)
    repeat(p.parse_args().directory)
