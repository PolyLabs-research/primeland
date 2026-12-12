"""Build a standalone offline explorer for the two rectangular prime sweeps."""
from design import CUTS,HERE
from model import series,phi,score,sign
import json,sys


def build():
    data=[]
    for k in ('test','map'):
        rows=list(series(k))
        p=sorted({r[0] for r in rows})
        q=sorted({r[1] for r in rows})
        assert [(r[0],r[1]) for r in rows]==[(i,j) for i in p for j in q]
        y=[r[4] for r in rows]
        fields=[[r[j] for r in rows] for j in range(4,5+len(CUTS))]
        data.append(dict(p=p,q=q,values=[[round(1e6*v) for v in z] for z in fields],
                         gain=[round(100*score(y,z),4) for z in fields[1:]],
                         right=[round(100*sign(y,z),4) for z in fields[1:]]))
    config=dict(grids=data,cuts=CUTS,counts=[sum(phi[1:k+1]) for k in CUTS])
    source=(HERE/'map.template').read_text()
    assert source.count('__DATA__')==1
    return source.replace('__DATA__',json.dumps(config,separators=(',',':')))


if __name__=='__main__':
    path=HERE/'prime-interaction.html'
    if sys.argv[1:]==['--check']:
        assert path.read_text()==build()
    else:
        assert len(sys.argv)==1
        path.write_text(build())
