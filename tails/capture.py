from analyse import save
from locations import locations
from statistics import mean


def summarise(lines,out):
    records=[]
    for job,line in zip(locations(),lines,strict=True):
        i,e,p,q,kind,n,low,high=job
        row,l,gl,h,gh=map(int,line.split())
        assert row==i
        checked=p*(q//100)
        for side,edge,total,found in [('sparse',low,l,gl),('dense',high,h,gh)]:
            assert 0<=found<=min(total,checked) and total<=p*q
            records.append(dict(id=i,exponent=e,p=p,q=q,kind=kind,N=n,tail=side,edge=edge,
                                starts=p*q,selected=checked,events=total,captured=found,
                                recall=found/total if total else '',precision=found/checked,
                                expected=total*checked/(p*q)))
    save(out/'locations.csv',records)
    summary=[]
    for e in (8,9,10,'all'):
        for side in ['sparse','dense']:
            group=[r for r in records if r['tail']==side and (e=='all' or r['exponent']==e)]
            starts,selected,events,captured,expected=[sum(r[c] for r in group) for c in
                                                      ('starts','selected','events','captured','expected')]
            valid=[r for r in group if r['events']]
            summary.append(dict(exponent=e,tail=side,grids=len(group),starts=starts,
                                selected=selected,events=events,captured=captured,
                                selected_share=selected/starts,recall=captured/events,
                                precision=captured/selected,lift=captured/expected,
                                mean_recall=mean(r['recall'] for r in valid),
                                above_random=sum(r['captured']>r['expected'] for r in valid),
                                no_events=len(group)-len(valid)))
    save(out/'location_summary.csv',summary)
    print('Pooled recall',[r['recall'] for r in summary[-2:]])
