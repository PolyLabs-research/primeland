from pathlib import Path
import csv

ROOT=Path(__file__).resolve().parent

def jobs():
    with (ROOT.parent/'windows'/'windows.csv').open() as src:
        for r in csv.DictReader(src):
            if r['mode']!='raw' or r['size']!='64':
                continue
            i=int(r['id'])
            e=int(r['exponent'])
            p,q=int(r['p']),int(r['q'])
            widths=[20,32,64,256,1024]
            if r['shape']=='balanced':
                widths.extend([p//2,p,q])
            widths=sorted(set(k for k in widths if k<=q))
            yield (i,r['shape'],e,p,q,r['class'],int(r['N']),int(r['L']),
                   0 if e<=7 else 2**18,2026121200+i,len(widths),*widths)

if __name__=='__main__':
    for args in jobs():print(*args)
