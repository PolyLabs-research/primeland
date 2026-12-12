"""Package the frozen forecasts and new measurements for offline inspection."""
from pathlib import Path
import csv
import json
import sys

HERE=Path(__file__).resolve().parent


def read(file):
    with (HERE/file).open() as f:
        return list(csv.DictReader(f))


def model(row):
    a,f,o,t=[float(row[k]) for k in ('scan_ns','shift_scan_ns','total_ns','shift_total_ns')]
    return [a+(o+t-a-f)/2,a-f]


def build():
    table=read('summary.csv')
    data={}
    for row in read('sparse-results.csv'):
        width=row['bits']
        if width not in data:
            data[width]={r['source']:model(r) for r in table
                         if r['bits']==width and r['source']!='mixed'}
            data[width].update(n=int(row['block_size']),points={})
        group=data[width]
        k=int(row['ordinary'])
        w=k/group['n']
        base,delta=[(1-w)*a+w*b for a,b in zip(group['close'],group['ordinary'])]
        assert abs(100*delta/base-float(row['predicted_pct']))<1e-6
        group['points'][k]=[float(row[key]) for key in (
            'total_pct','total_pct_low','total_pct_high','actual_miss_pct','total_ns','shift_total_ns')]
    source=(HERE/'mix.template').read_text()
    assert source.count('__RESULTS__')==1
    return source.replace('__RESULTS__',json.dumps(data,separators=(',',':')))


if __name__=='__main__':
    path=HERE/'rare-misses.html'
    if sys.argv[1:]==['--check']:
        assert path.read_text()==build()
    else:
        assert len(sys.argv)==1
        path.write_text(build())
