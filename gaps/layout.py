"""Independently count the jump lengths and table entries."""
from cases import fresh
from larger import larger
from io import StringIO
import csv


def layout(p,q,n):
    # Independent squares lookup. Position zero is the fixed column.
    squares=bytearray(q)
    for i in range(q):
        squares[i*i%q]=1
    b=bytearray(squares[(i*i-n)%q] for i in range((1-p)//2,(1-p)//2+q))
    length=(q+1)//2
    tally=[0]*65
    k=span=entries=0
    for j in range(length):
        k+=b[j]!=b[(j+p)%q]
        span+=1
        if k==8 or span==64 or j==length-1:
            tally[span]+=1
            entries+=1<<k
            k=span=0
    assert sum(i*v for i,v in enumerate(tally))==length
    return length,sum(tally),entries,max(i for i,v in enumerate(tally) if v),tally[64]


def table():
    out=StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow('id band p q columns groups entries longest length64'.split())
    for i,e,p,q,kind,n,*_ in fresh()+larger():
        w.writerow((i,e,p,q,*layout(p,q,n)))
    return out.getvalue()


if __name__=='__main__':
    print(table(),end='')
