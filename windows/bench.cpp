#include "windows.hpp"
#include <iostream>
#include <chrono>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using Clock=chrono::steady_clock;

__attribute__((noinline)) Answer cold(I h,I n,Query query,bool use_index){
    Problem s(h,n);
    if(use_index) return ask(Index(s),query);
    return ask(Scan(s,query.ranked || query.width>2*(s.p+s.q)),query);
}
template<class F>
I time_batch(F f,int reps,Query w,I period,bool vary){
    auto begin=Clock::now();
    for(int i=0;i<reps;i++){
        Answer ans=f(w);
        asm volatile("" : : "m"(ans) : "memory");
        if(vary){
            w.start+=period*61803/100000;
            if(w.start>=period) w.start-=period;
        }
    }
    return chrono::duration_cast<chrono::nanoseconds>(Clock::now()-begin).count();
}
int main(int argc,char** argv){
    string shape,kind,mode,size;
    int e,p,q,id=0;
    I n,start,width;
    bool timing=argc>1 && string(argv[1])=="time";
    while(cin>>shape>>e>>p>>q>>kind>>n>>mode>>size>>width>>start){
        I h=I(p)*q;
        Problem s(h,n);
        assert(p==s.p && q==s.q && gcd(n,h)==1);
        Query w{mode=="rank",start,width};
        bool compare=e<=9 || (!w.ranked && width<=4096);
        Index index(s);
        Answer ref=ask(index,w);
        assert(ref.bins.a>=0 && ref.bins.b>=0 && ref.bins.c>=0);
        assert(ref.bins.size()<=ref.span);
        if(w.ranked && w.width){
            assert(index.rank(ref.first)==w.start%s.length);
            I end=(ref.first+ref.span-1)%h;
            assert(weight(s,ref.first) && weight(s,end));
            assert(index.rank(end)==(w.start+w.width-1)%s.length);
            assert(ref.bins.size()==w.width);
        }
        if(!timing){
            if(compare) assert(cold(h,n,w,false)==ref);
            cout<<id++<<' '<<s.length<<' '<<ref.first<<' '<<ref.span<<' '
                <<ref.bins.a<<' '<<ref.bins.b<<' '<<ref.bins.c<<'\n';
            continue;
        }
        const I period=w.ranked?s.length:h;
        // Packed direct tables for repeated queries. No global prefix array.
        unique_ptr<Scan> scan;
        if(compare) scan=make_unique<Scan>(s);
        int repeats=max(1,12000/(p+q));
        int warm=max<I>(1,min<I>(128,3000000/(w.ranked?h:width)));
        if(!compare) warm=1;
        if(compare){
            Query v=w;
            for(int i=0;i<warm;i++){
                assert(ask(index,v)==ask(*scan,v));
                v.start=(v.start+period*61803/100000)%period;
            }
        }
        for(int r=-1;r<5;r++){
            for(int j=0;j<4;j++){
                int m=(id+r+1+j)%4;
                if(!compare && m%2==0) continue;
                int reps=r<0?1:m<2?repeats:warm;
                I ns;
                if(m<2) ns=time_batch([&](Query v){return cold(h,n,v,m==1);},reps,w,period,false);
                else if(m==2) ns=time_batch([&](Query v){return ask(*scan,v);},reps,w,period,true);
                else ns=time_batch([&](Query v){return ask(index,v);},reps,w,period,true);
                if(r>=0) cout<<id<<' '<<m<<' '<<r<<' '<<reps<<' '<<ns<<'\n';
            }
        }
        id++;
    }
    assert(cin.eof());
}
