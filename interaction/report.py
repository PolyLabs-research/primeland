"""Regenerate summaries. All signed scores use zero as the reference."""
import csv,io,sys
from math import sqrt,log,isqrt
from design import HERE,CUTS,read
from model import factor,forecast,series,rms,score,sign,periodic,residue_models,missing
from bigger import BUDGETS


def decimal(x):
    return f'{x:.9g}'


def ordinary():
    a,b,c=[list(series(k)) for k in ('map','test','scale')]
    labels=['b'+str(t) for t in CUTS]
    base=rms([r[4] for r in a])
    logbase=rms([sqrt(log(r[0])) for r in a])
    header=['panel','pairs','p_min','p_max','rms_I_ppm','rms_J','flat','log','geometric','expected_b64','sign_b64']
    output=[header+labels]
    parts=[('map',a),('test',b),('scale',c),('largest_two',c[-192:])]
    parts.extend((f'power{k}',[r for r in c if r[2]==k]) for k in range(10,16))
    parts.extend((f'ratio{t}',[r for r in c if r[3]==t]) for t in (105,160,240,540))
    for label,group in parts:
        ps=[r[0] for r in group]
        y=[r[4] for r in group]
        raw=[r[4]/sqrt(r[0]*r[1]) for r in group]
        g=[forecast(*r[:2]) for r in group]
        expected=rms([v for v,t in g])
        share=sum(v*v*t for v,t in g)/(len(group)*expected**2)
        estimates=[[r[5+j] for r in group] for j in range(len(CUTS))]
        vals=[1e6*rms(raw),rms(y),base,base*rms([sqrt(log(p)) for p in ps])/logbase,
              expected,share,sign(y,estimates[6])]
        output.append([label,len(y),min(ps),max(ps),*map(decimal,vals+[score(y,z) for z in estimates])])
    controls=[['kind','rule','test','scale']]
    for n,key in residue_models():
        controls.append(['transfer',n,*[decimal(score([r[4] for r in t],periodic(a,t,key))) for t in (b,c)]])
    corner=[['method','map','test']]
    m,n=missing(a),missing(b)
    for k in m:
        corner.append([k,decimal(m[k]),decimal(n[k])])
    return {'scores':output,'residues':controls,'corner':corner}


def extension():
    new,archive=(read(HERE/(k+'.csv')) for k in ('new','archive'))
    cols=['panel','pairs','rms_I_ppm','rms_J','cut_min','cut_max','min_count','max_count',
          'min_pct_upper','max_pct_upper','pooled_pct_upper','sign_chosen',*BUDGETS]
    output=[cols]
    for name,rows in [('new',new)]+[(str(k),[r for r in new if int(r['band'])==k]) for k in
                (50000,100000,200000)]+[('additional',archive[:-4]),('trillion',archive[-4:])]:
        counts,cuts,all_pairs,ys,raw=[],[],[],[],[]
        z={t:[] for t in BUDGETS}
        for r in rows:
            p,q=int(r['p']),int(r['q'])
            norm=float(factor(p,q))
            raw.append(norm*int(r['whole']))
            ys.append(raw[-1]*sqrt(p*q))
            for t in z:
                z[t].append(norm*int(r[t])*sqrt(p*q))
            counts.append(int(r['count']))
            cuts.append(int(r['cut']))
            all_pairs.append(p*(p-1)//2)
        pct=[100*k/m for k,m in zip(counts,all_pairs)]
        vals=[min(pct),max(pct),100*sum(counts)/sum(all_pairs),sign(ys,z['chosen'])]
        output.append([name,len(rows),decimal(1e6*rms(raw)),decimal(rms(ys)),min(cuts),max(cuts),
                       min(counts),max(counts),*map(decimal,vals+[score(ys,z[t]) for t in z])])
    return {'budgets':output}


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--check'])
    for name,rows in {**ordinary(),**extension()}.items():
        f=io.StringIO()
        csv.writer(f,lineterminator='\n').writerows(rows)
        path=HERE/(name+'.csv')
        if '--check' in sys.argv:
            assert f.getvalue().encode()==path.read_bytes()
        else:
            path.write_text(f.getvalue())
        print(name,len(rows)-1)
