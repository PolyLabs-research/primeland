"""Verify the panel and derive paired comparisons from exact counts and timings."""
import argparse
import csv
import io
from pathlib import Path
from statistics import mean
import subprocess

from cases import ROOT,jobs
from bench import benchmark
from scaling import estimate
from fixed import fixed


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def table(rows):
    buf=io.StringIO()
    writer=csv.DictWriter(buf,fieldnames=rows[0].keys(),lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k:f'{v:.8f}' if isinstance(v,float) else v for k,v in row.items()})
    return buf.getvalue()


def records(cases,path,prefix=''):
    predictions=read(ROOT/(prefix+'predictions.csv'))
    raw=read(path)
    assert len(cases)==len(raw)==len(predictions)==(120 if prefix else 180)
    out=[]
    for order,(case,t) in enumerate(zip(cases,raw)):
        i,e,p,q,kind,n,low,high=case
        assert i==int(t['id'])==int(predictions[i]['id'])
        assert int(t['scan_first'])==1-order%2
        stats={k:int(t[k]) for k in ['clear','whole','individual','after512','sparse','dense']}
        time={k:float(t[k]) for k in ['scan_setup','scan_s','rule_setup','rule_s']}
        assert all(0<time[s+'_setup']<time[s+'_s'] for s in ('scan','rule'))
        assert min(stats.values())>=0
        assert stats['clear']+stats['whole']+stats['individual']==p*q
        assert stats['whole']<=stats['sparse']+stats['dense']<=p*q-stats['clear']<=stats['after512']<=p*q
        ppm=1e6*stats['individual']/(p*q)
        both,keep=(float(predictions[i][k]) for k in ('both_shuffled_ppm','keep_q_ppm'))
        sub=float(predictions[i]['keep_q_512_ppm'])
        out.append(dict(after512_rate=100*stats['after512']/(p*q),pred512=sub,err512=abs(sub-1e6*stats['after512']/(p*q)),id=i,band=('fixed' if prefix else e),p=p,q=q,kind=kind,ratio=q/p,starts=p*q,ppm=ppm,
                        approx=1e6*estimate(p,q),both=both,keep=keep,err_both=abs(both-ppm),err_keep=abs(keep-ppm),
                        **stats,**time))
    out.sort(key=lambda r:r['id'])
    assert len({(r['p'],r['q']) for r in out})==len(cases)//3
    if prefix:
        ordered=sorted(cases)
        for base in range(0,len(cases),15):
            for k in range(3):
                series=ordered[base+k:base+15:3]
                assert len({(p,n%p,kind) for i,e,p,q,kind,n,lo,hi in series})==1
    return out


def pool(rows):
    def total(k):
        return sum(r[k] for r in rows)
    def avg(k):
        return mean(r[k] for r in rows)
    h=total('starts')
    s0,s,r0,r=(total(k) for k in ('scan_setup','scan_s','rule_setup','rule_s'))
    return dict(grids=len(rows),starts=h,events=total('sparse')+total('dense'),
                indiv=total('individual'),avg_ppm=avg('ppm'),avg512_pct=avg('after512_rate'),ppm=1e6*total('individual')/h,
                after512_pct=100*total('after512')/h,approx_ppm=avg('approx'),both_ppm=avg('both'),keep_ppm=avg('keep'),
                pred512_pct=avg('pred512')/10000,mae512_ppm=avg('err512'),
                mae_both=avg('err_both'),mae_keep=avg('err_keep'),
                reduction=100*(1-avg('err_keep')/avg('err_both')),
                scan_setup=s0,scan_s=s,rule_setup=r0,rule_s=r,speed=s/r,
                no_scan_setup=(s-s0)/r,loops=(s-s0)/(r-r0))


def analyse(rows,prefix=''):
    bands=['fixed'] if prefix else [10,11,12]
    pairs=[]
    for j in range(0,len(rows),3):
        group=rows[j:j+3]
        assert len({r['p'] for r in group})==1
        assert [r['kind'] for r in group]==['SS','SN','NS']
        first=group[0]
        pairs.append(dict(matched_set=j//15,band=first['band'],p=first['p'],q=first['q'],
                          ratio=first['ratio'],**pool(group)))
    summary=[]
    for e in bands:
        for step in range(5):
            group=[r for r in rows if r['band']==e and (r['id']//3)%5==step]
            summary.append(dict(band=e,ratio=mean(r['ratio'] for r in group),**pool(group)))
    for e in (['all'] if prefix else bands+['all']):
        group=[r for r in rows if r['band']==e or e=='all']
        summary.append(dict(band=e,ratio='all',**pool(group)))
    matched=[]
    for j in range(len(pairs)//5):
        g=pairs[5*j:5*j+5]
        assert all(a['ratio']<b['ratio'] for a,b in zip(g,g[1:]))
        result=dict(matched_set=j,band=g[0]['band'])
        for k in ('ppm','both_ppm','keep_ppm','after512_pct','speed','no_scan_setup','loops'):
            inc=1 if k in ('ppm','both_ppm','keep_ppm','after512_pct') else -1
            result[k+'_ends']=int(inc*(g[-1][k]-g[0][k])>0)
            result[k+'_ordered']=int(all(inc*(b[k]-a[k])>0 for a,b in zip(g,g[1:])))
        result['joint']=result['ppm_ends']*result['speed_ends']
        matched.append(result)
    # Exploratory rank diagnostic. Compare within a matched set and class.
    order=[]
    for i,a in enumerate(rows):
        for b in rows[i+3:(i//15+1)*15:3]:
            assert a['kind']==b['kind'] and a['ratio']<b['ratio']
            assert all(a[k]!=b[k] for k in ('ppm','keep','both'))
            order.append(dict(left_id=a['id'],right_id=b['id'],kind=a['kind'],
                              reversed=int(a['ppm']>b['ppm']),
                              correct_both=int((a['both']<b['both'])==(a['ppm']<b['ppm'])),
                              correct_q=int((a['keep']<b['keep'])==(a['ppm']<b['ppm']))))
    print('Correct order using both shuffled and keeping q, out of',len(order),
          sum(x['correct_both'] for x in order),sum(x['correct_q'] for x in order))
    print('Counts out of',len(matched),'matched sets')
    print({k:sum(r[k] for r in matched) for k in list(matched[0])[2:]})
    print('Grids with smaller prediction error keeping q',sum(r['err_keep']<r['err_both'] for r in rows))
    print('Pooled results',summary[-1])
    rel=[abs(r['approx']/r['both']-1) for r in rows]
    print('Approximation vs finite shuffle, mean and worst relative errors',mean(rel),max(rel))
    print('Observed checks per million at each scale (equal grid weight)',
          [mean(r['ppm'] for r in rows if r['band']==e) for e in bands])
    print('Panel   q/p    observed  both    keep q   speed   no scan setup   loops')
    for r in summary[:len(bands)*5]:
        print(f"{r['band']:2} {r['ratio']:8.3f} {r['ppm']:8.1f} {r['both_ppm']:8.1f}"
              f" {r['keep_ppm']:8.1f} {r['speed']:8.2f} {r['no_scan_setup']:8.2f} {r['loops']:8.2f}")
    return {prefix+'order.csv':table(order),prefix+'pairs.csv':table(pairs),prefix+'summary.csv':table(summary),prefix+'matched.csv':table(matched)}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true',help='repeat the hardware measurements')
    parser.add_argument('--data-only',action='store_true',help='verify saved tables without NumPy')
    args=parser.parse_args()
    subprocess.run(['sha256sum','-c','plan.sha256','follow.sha256','fixed.sha256'],cwd=ROOT,check=True)
    if not args.data_only:
        import models
        models.brute()
    for prefix,cases,inp,timing in [('',jobs(),'inputs.txt','ratio-times.csv'),
                                    ('fixed-',fixed(),'fixed.txt','fixed-times.csv')]:
        assert ''.join(' '.join(map(str,r))+'\n' for r in cases)==(ROOT/inp).read_text()
        if not args.data_only:
            assert models.predictions(cases)==(ROOT/(prefix+'predictions.csv')).read_text()
        saved=records(cases,ROOT/timing,prefix)
        for name,text in analyse(saved,prefix).items():
            assert text==(ROOT/name).read_text()
        if args.full:
            out=Path(prefix+'ratio-retime.csv')
            benchmark(ROOT/inp,out)
            fresh=records(cases,out,prefix)
            for a,b in zip(saved,fresh):
                for k in ('clear','whole','individual','after512','sparse','dense'):
                    assert a[k]==b[k]
            analyse(fresh,prefix)


if __name__=='__main__':
    main()
