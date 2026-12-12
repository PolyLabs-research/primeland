"""Price the expected fraction needing subdivision from prior timing data."""
import csv
from pathlib import Path
from statistics import linear_regression,mean

ROOT=Path(__file__).resolve().parent
WIDTHS=(256,512,1024,2048)


def fit():
    with (ROOT/'calibration.csv').open() as f:
        data=list(csv.DictReader(f))
    cases={r[0]:r for r in map(str.split,(ROOT/'calibration.txt').read_text().splitlines())}
    with (ROOT.parent/'ratio/ratio-times.csv').open() as f:
        known={r['id']:r for r in csv.DictReader(f)}
    seen=set()
    for r in data:
        key=(r['id'],r['width'],r['rep'])
        assert key not in seen
        seen.add(key)
        assert all(r[k]==known[r['id']][k] for k in ('sparse','dense','individual'))
    assert seen=={(i,str(w),str(rep)) for i,c in cases.items() for w in WIDTHS
                 for rep in range(1 if c[1]=='12' else 2)}
    coefficients=[]
    fixed={}
    for e in (10,11,12):
        costs=[]
        for w in WIDTHS:
            group=[r for r in data if int(cases[r['id']][1])==e and int(r['width'])==w]
            x=[float(r['keep']) for r in group]
            y=[1e12*float(r['seconds'])/(int(cases[r['id']][2])*int(cases[r['id']][3])) for r in group]
            slope,intercept=linear_regression(x,y)
            assert slope>0 and intercept>0
            coefficients.append(f'    {{{intercept:.8f}, {slope:.8f}}},')
            costs.append(mean(y))
        fixed[e]=WIDTHS[costs.index(min(costs))]
    header='''#pragma once
// Generated from the archived calibration run. Units are seconds per trillion starts.
inline int choose(int p,int q,const Rates& rates){
    constexpr double cost[12][2]={
'''+ '\n'.join(coefficients)+'''
    };
    I h=I(p)*q;
    int base=h<31622776602LL?0:(h<316227766017LL?4:8);
    int best=0;
    double minimum=1e99;
    for(int i=0;i<4;i++){
        double score=cost[base+i][0]+cost[base+i][1]*rates[i];
        if(score<minimum){ minimum=score; best=i; }
    }
    return best;
}
'''
    return header,fixed


if __name__=='__main__':
    header,base=fit()
    (ROOT/'fit.hpp').write_text(header)
    print(base)
