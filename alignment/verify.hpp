#pragma once
#include "score.hpp"
using Counts=array<I,2>;
struct Bits {
    vector<U> v;
    Bits(const vector<int>& x,int period,int length):v(length/64+3){
        for(int i=0;i<length;i++) v[i/64]|=U(x[i%period])<<(i%64);
    }
    U word(int i) const {
        int k=i/64,s=i%64;
        return s? (v[k]>>s)|(v[k+1]<<(64-s)):v[k];
    }
};

Counts check_runs(const Case& c,const Cycles& m,Rule method,const Selected& selected,bool fixed=true){
    int p=c.p,q=c.q;
    Bits a(m.a,p,2*p),b(m.b,q,q+p);
    Counts hits{};
    for(int side:{0,1}){
        int threshold=side?c.high:c.low;
        I done=0;
        for(int row=0;row<(method==Longer?p:1);row++){
            int last=-p,overlap=0,d=0;
            for(auto run:selected[side]){
                int l=run.l,r=run.r;
                // Bridge short gaps in the longer-cycle template by rolling.
                if(method==Longer && l-last<=p/64){
                    for(int y=last;y<l;y++) overlap+=m.a[d+y]*m.delta[y];
                }else{
                    d=I(row+run.t)*q%p;
                    int start=(d+l)%p;
                    overlap=0;
                    for(int j=0;j<p/64*64;j+=64)
                        overlap+=__builtin_popcountll(a.word(start+j)&b.word(l+j));
                    int k=p/64*64;
                    overlap+=__builtin_popcountll(a.word(start+k)&b.word(l+k)&((U(1)<<(p-k))-1));
                }
                for(int y=l;y<r;y++){
                    hits[side]+=side?overlap>=threshold:overlap<=threshold;
                    overlap+=m.a[d+y]*m.delta[y];
                }
                last=r;
                done+=r-l;
            }
        }
        if(fixed) assert(done==c.budget());
    }
    return hits;
}

Counts full_scan(const Case& c,const Cycles& m){
    int x=inner_product(m.a.begin(),m.a.begin()+c.p,m.b.begin(),0),initial=x;
    Counts hits{};
    for(int t=0;t<c.p;t++){
        int d=I(t)*c.q%c.p;
        for(int y=0;y<c.q;y++){
            hits[0]+=x<=c.low;
            hits[1]+=x>=c.high;
            x+=m.a[d+y]*m.delta[y];
        }
    }
    assert(x==initial);
    return hits;
}
