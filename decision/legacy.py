"""Optional transfer check against the separate, earlier multi-window archive.

Requires its local end_to_end_scales source tree, compiled dependencies and
input archive. Build three temporary variants without changing those files.
"""
from pathlib import Path
import sys,os,csv,tempfile,subprocess,random,hashlib,json,re
from time import thread_time_ns

HERE=Path(__file__).resolve().parent
ROUTES=['archive','retain143','split143']


def patch(s,variant):
    if not variant:
        return s
    first=s.index('    compression::ByteReader<143> pair(')
    end=s.index('    const u64 even_mask=',first)
    start=s.index('        u64 mask=std::apply',end)
    tail=s.index('        if (count-i<64)',start)
    if variant==1:
        more='    compression::ByteReader<143> pair(w.target_mod,m);'
        join='pair.next(m)'
        advance=''
    else:
        more='    u64 lo=row<11>(w.target_mod)[m%11],hi=row<13>(w.target_mod)[m%13];'
        join='lo & hi'
        advance='lo=(lo>>(64%11))|(lo<<(11-64%11)); hi=(hi>>(64%13))|(hi<<(13-64%13));'
    # The optional 81 route instantiates the same template. Leave it alone.
    template=s.index('template<unsigned K,unsigned... P>')
    stop=s.index('using Fn=',tail)
    shifted=s[template:first].replace('bool scan(', 'bool shifted_scan(')+more+"""
    static_assert(((P>1 && P<64 && 64%P!=0) && ...));
    std::array<u64,sizeof...(P)> words{row<P>(w.target_mod)[m%P]...};
"""+s[end:start]+"""
        u64 mask=even_mask & """+join+""";
        unsigned pos=0;
        for(u64 word:words) mask &= word;
        auto advance=[&](unsigned period){
            auto& v=words[pos++];
            v=(v>>(64%period))|(v<<(period-64%period));
        };
        (advance(P),...);
        """+advance+"""
"""+s[tail:stop]
    return s[:stop]+shifted+s[stop:].replace('scan<','shifted_scan<')


def source(path,variant):
    # Inline only the include chain to race.cpp. Preserve all other includes.
    infile=path.resolve()
    text=infile.read_text()
    if path.name=='race.cpp':
        text=patch(text,variant)
    def local(m):
        p=(infile.parent/m[1]).resolve()
        if p.suffix=='.cpp' and infile.name!='race.cpp':
            return source(p,variant)
        return '#include "'+str(p)+'"'
    return re.sub(r'^#include "([^"]+)"',local,text,flags=re.M)


def run(directory):
    sys.path.insert(0,str(directory))
    import scale_config as c
    ns=c.read(directory/'public.json.gz')
    answers=c.read(directory/'answers.json.gz')
    hashes={f:hashlib.sha256((directory/f).read_bytes()).hexdigest()
            for f in ['public.json.gz','answers.json.gz','cross_width.cpp','scale_config.py','../../../../race.cpp']}
    data=[]
    with tempfile.TemporaryDirectory() as temp:
        engines=[]
        for j in range(3):
            cpp=Path(temp)/f'variant{j}.cpp'
            lib=cpp.with_suffix('.so')
            cpp.write_text(source(directory/'cross_width.cpp',j))
            subprocess.run([*c.OLD.FLAGS,'-I'+str(c.OLD.HEADER),str(cpp),str(c.OLD.LIB),
                            '-l:libgmp.so.10','-o',lib],check=True)
            engines.append(c.Engine(lib))
        for bits in [40,48]:
            key=f'ordinary-{bits}'
            values=list(map(int,ns[key]))
            truth=[sorted(map(int,r)) for r in answers[key]]
            assert len(values)==12288
            detail=engines[0].scan(values,bits,0,True)
            for e in engines:
                assert e.scan(values,bits,0,True)==detail
                e.complete(values[:128],bits,0)
            rng=random.Random(f'Primeland legacy {bits} 12 Dec')
            for j in range(0,len(values),64):
                idx=list(range(j,j+64))
                order=[0,1,2]
                rng.shuffle(order)
                for rep in range(3):
                    rng.shuffle(idx)
                    batch=[values[i] for i in idx]
                    for k in order[rep:]+order[:rep]:
                        ans,raw,(total,cpu)=engines[k].complete(batch,bits,0)
                        assert raw==[detail[i][0] for i in idx]
                        for pair,i in zip(ans,idx,strict=True):
                            assert sorted(int(x) for x,t in pair if t==1)==truth[i]
                        data.append([bits,j//64,rep,ROUTES[k],cpu,total])
            print(bits,'all answers and traces matched',flush=True)
    with (HERE/'legacy.csv').open('x') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['bits','block','pass','mode','scanner_ns','complete_ns'])
        w.writerows(data)
    with (HERE/'legacy.json').open('x') as f:
        json.dump(hashes,f,indent=1)
        f.write('\n')


if __name__=='__main__':
    run(Path(sys.argv[1]).resolve())
