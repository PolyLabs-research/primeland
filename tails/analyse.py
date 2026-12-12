"""Evaluate each threshold at the same grid size and density."""
import csv
from collections import defaultdict
from statistics import mean
from cases import jobs
from laws import controls,cutoff
from math import prod


def load(lines):
    result={}
    for line in lines:
        mode,i,k,*entries=line.split()
        key=(mode,int(i),int(k))
        assert key not in result
        result[key]={int(x):int(n) for x,n in (t.split(':') for t in entries)}
    return result


def save(path,rows):
    with path.open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def compute(lines,out):
    hist={key:v for key,v in load(lines).items() if key[0]!="Q"}
    results,zeros=[],[]
    grouped=defaultdict(list)
    for i,shape,e,p,q,kind,n,length,trials,seed,count,*widths in jobs():
        h=p*q
        a=(p+1)//2 if kind[0]=='S' else (p-1)//2
        b=(q+1)//2 if kind[1]=='S' else (q-1)//2
        assert a*b==length and count==len(widths)
        for k in widths:
            mode='S' if trials and k!=20 else 'E'
            hits=hist.pop((mode,i,k))
            total=sum(hits.values())
            assert total==(h if mode=='E' else trials)
            if mode=='E':
                assert sum(x*v for x,v in hits.items())==k*length
            if trials and k==20:
                assert sum(hist.pop(('S',i,k)).values())==trials
            local=hist.pop(('P',i,k))
            assert sum(local.values())==p and sum(x*v for x,v in local.items())==k*a
            label={p:'p',q:'q',p//2:'half_p'}.get(k,str(k)) if shape=='balanced' else str(k)
            info=dict(id=i,shape=shape,exponent=e,p=p,q=q,kind=kind,N=n,H=h,L=length,width=label,
                      k=k,method=mode,starts=total)
            zeros.append(dict(**info,empty=hits.get(0,0),rate=hits.get(0,0)/total,
                              shuffled=prod((h-length-j)/(h-j) for j in range(k)) if k<=1024 else '',
                              observed_min=min(hits),observed_max=max(hits)))
            for upper,name in enumerate(['sparse','dense']):
                edge,ref=cutoff(h,length,k,upper)
                if edge is None:
                    raise ValueError((i,k,name))
                value=sum(v for x,v in hits.items() if (x>=edge if upper else x<=edge))
                loc,fixed=controls(p,q,a,b,k,local,edge,upper)
                row=dict(**info,tail=name,edge=edge,hits=value,rate=value/total,
                         global_shuffle=ref,local_shuffle=loc,keep_p=fixed)
                results.append(row)
                grouped[shape,e,label,name].append(row)
    assert not hist
    save(out/'tails.csv',results)
    save(out/'empty.csv',zeros)
    summary=[]
    for keys,group in grouped.items():
        shape,e,label,tail=keys
        obs=mean(r['rate'] for r in group)
        row=dict(shape=shape,exponent=e,width=label,tail=tail,method=group[0]['method'],
                 grids=len(group),observed=obs)
        for col in ('global_shuffle','local_shuffle','keep_p'):
            ref=mean(r[col] for r in group)
            row[col]=ref
            row[col+'_ratio']=obs/ref if ref else ''
            row[col+'_above']=sum(r['rate']>r[col] for r in group)
        summary.append(row)
    save(out/'summary.csv',summary)
    print(len(zeros),'window distributions,',len(results),'tail checks')


def width_p(lines,out):
    from follow import follow
    from laws import condition
    from math import fsum
    hist=load(lines)
    fresh=[]
    for i,shape,e,p,q,kind,n,length,trials,seed,count,k in follow():
        assert k==p and count==1
        a=(p+1)//2 if kind[0]=='S' else (p-1)//2
        b=(q+1)//2 if kind[1]=='S' else (q-1)//2
        h=p*q
        assert a*b==length and 0<n<h
        assert (pow(n,(p-1)//2,p)==1)==(kind[0]=='S')
        assert (pow(n,(q-1)//2,q)==1)==(kind[1]=='S')
        local=hist.pop(('Q',i,k))
        assert sum(local.values())==q and sum(x*v for x,v in local.items())==p*b
        hits=hist.pop(('S',i,k))
        assert sum(hits.values())==trials
        for upper,name in enumerate(['sparse','dense']):
            edge,ref=cutoff(h,length,k,upper)
            value=sum(v for x,v in hits.items() if (x>=edge if upper else x<=edge))
            loc=condition(q,b,edge,upper)(a)
            tail=condition(p,a,edge,upper)
            fixed=fsum(nv*tail(m) for m,nv in local.items())/q
            fresh.append(dict(id=i,exponent=e,p=p,q=q,kind=kind,N=n,N_mod_q=n%q,
                              tail=name,edge=edge,hits=value,starts=trials,rate=value/trials,
                              global_shuffle=ref,local_shuffle=loc,keep_q=fixed))
    assert not hist
    save(out/'fresh.csv',fresh)
    summary=[]
    for e in [8,9,10,12,'all']:
        for name in ['sparse','dense','both']:
            g=[r for r in fresh if (r['exponent']==e or e=='all') and (r['tail']==name or name=='both')]
            pairs=defaultdict(list)
            for r in g:
                pairs[r['id']//2,r['tail']].append(r)
            for x,y in pairs.values():
                assert x['N_mod_q']==y['N_mod_q'] and x['N']!=y['N']
                assert x['keep_q']==y['keep_q'] and x['local_shuffle']==y['local_shuffle']
            row=dict(exponent=e,tail=name,cases=len(g),observed=mean(r['rate'] for r in g))
            for col in ('global_shuffle','local_shuffle','keep_q'):
                row[col]=mean(r[col] for r in g)
                row[col+'_mae']=mean(abs(r['rate']-r[col]) for r in g)
            row['reduction']=1-row['keep_q_mae']/row['local_shuffle_mae']
            row['paired_difference']=mean(abs(x['rate']-y['rate']) for x,y in pairs.values())
            row['improved']=sum(abs(r['rate']-r['keep_q'])<abs(r['rate']-r['local_shuffle']) for r in g)
            summary.append(row)
    save(out/'fresh_summary.csv',summary)
    print('Width p follow-up, reduction',summary[-1]['reduction'])
