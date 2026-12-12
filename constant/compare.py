"""Report dimensionless mean square ratios. The inputs are exact integers."""
from fractions import Fraction as F
from io import StringIO
import csv
import sys
from study import HERE,CLASSES,parse,read,finite,leading,bounds
from diagonal import prediction


def compare():
    buff=StringIO()
    out=csv.writer(buff,lineterminator='\n')
    out.writerow(['p','q','starts','units','M_over_leading','M_over_fair_bits',
                  *[k+'_over_leading' for k in CLASSES],'bound_low','bound_high'])
    scale=10**13
    def down(z):
        a=z.numerator*scale//z.denominator
        return f'{a//scale}.{a%scale:013d}'
    def up(z):
        return down(z+F(1,scale))
    for name in ['population','large']:
        for row in read(HERE/(name+'.csv')):
            p,q,u,v=parse(row)
            data=[p,q,p*q,(p-1)*(q-1)]
            lead=leading(p,q)
            lo,hi=bounds(p,q,prediction(p),prediction(q))
            if name=='population':
                fair=finite(p,q)[1]/(64*p*q)
                assert lo<=u*lead<=hi
                data.extend(format(float(t),'.13f') for t in [u,u*lead/fair,*v])
            else:
                assert (lo,hi)==(lead*u,lead*v)
                data.extend(['']*6)
            out.writerow([*data,down(lo/lead),up(hi/lead)])
    return buff.getvalue()


if __name__=='__main__':
    data=compare()
    if sys.argv[1:]==['--check']:
        assert data==(HERE/'comparison.csv').read_text()
    else:
        assert len(sys.argv)==1
        print(data,end='')
