"""Tabulate answers, paired timings and exact all-start bounds on mass deviations."""
from collections import defaultdict
from statistics import mean,median
from subprocess import check_output
import csv
import gzip


def save(path, columns, rows):
    with path.open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def answers(data,bench,audit):
    rows=data.splitlines()
    measurements=check_output([bench],input=data,text=True).splitlines()
    assert len(rows)==len(measurements)
    output,proof=[],[]
    for i,(job,result) in enumerate(zip(rows,measurements)):
        shape,e,p,q,kind,n,mode,size,k,start=job.split()
        idx,length,x,span,c1,c2,c4=map(int,result.split())
        assert i==idx
        p,q,k=int(p),int(q),int(k)
        h=p*q
        mass=c1+2*c2+4*c4
        live=c1+c2+c4
        total=(p-1)*(q-1)
        period=h if mode=='raw' else length
        assert not (mode=='rank' and live!=k)
        deviation=abs(mass*period-k*total)/(k*total)
        output.append([i,shape,e,p,q,kind,n,mode,size,k,start,length,x,span,span-live,
                       c1,c2,c4,mass,live/span,deviation])
        proof.append(f'{p} {q} {n} {mode} {start} {k} {length} {x} {span} {c1} {c2} {c4}\n')
    print(check_output([audit],input=''.join(proof),text=True).strip())
    return output


def bounds(rows):
    # Count cyclic windows of k survivors. An exception means a weight below 4.
    for i,shape,e,p,q,kind,n,mode,size,k,start,L,*_ in rows:
        if mode!='rank' or size!='64':
            continue
        roots_p=2 if kind[0]=='S' else 0
        roots_q=2 if kind[1]=='S' else 0
        ordinary=(p-1-roots_p)//2*((q-1-roots_q)//2)
        exceptional=L-ordinary
        total=(p-1)*(q-1)
        deficit=4*L-total
        assert 0<=deficit<=4*exceptional
        assert 2*L<total
        clean=max(0,L-k*exceptional)
        # Fractional mean absolute error of a k-entry weight sum from its mean.
        lower=2*clean*deficit/(L*total)
        upper=2*ordinary*deficit/(L*total)
        yield [i,shape,e,kind,L,exceptional,clean,clean/L,lower,upper]


def timing(rows,archive,out,tag=''):
    samples=defaultdict(dict)
    with gzip.open(archive,'rt') as f:
        for line in f:
            i,m,r,reps,ns=map(int,line.split())
            assert 0<=r<5 and r not in samples[i,m] and reps>0
            samples[i,m][r]=ns/reps/1000
    group=defaultdict(list)
    pairs=[]
    for row in rows:
        i,shape,e,p,q,kind,n,mode,size,k=row[:10]
        times=[]
        for m in range(4):
            a=samples.pop((i,m),{})
            if int(e)>9 and not(mode=='raw' and k<=4096) and not m%2:
                assert not a
                times.append(None)
            else:
                assert len(a)==5
                times.append(median(a.values()))
        group[shape,e,mode,size].append((times,row[-1]))
        pairs.append([i,*times])
    assert not samples
    names='cold_scan_us cold_index_us warm_scan_us warm_index_us'
    save(out/(tag+'paired.csv'),'id '+names,pairs)
    results=[]
    for key,panel in group.items():
        vals=[mean(col) if col[0] is not None else None for col in zip(*(t for t,d in panel))]
        ratio=[vals[j]/vals[j+1] if vals[j] is not None else None for j in (0,2)]
        results.append([*key,len(panel),*vals,*ratio,mean(d for t,d in panel)])
    save(out/(tag+'summary.csv'),'shape exponent mode size cases '+names+
         ' cold_ratio warm_ratio mean_abs_relative_mass_deviation',results)
