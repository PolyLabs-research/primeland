#pragma once
#include "kernel.hpp"
constexpr array<int,4> widths={256,512,1024,2048};
using Rates=array<double,4>;

// Normal approximation to finite-population overlaps, with continuity
// correction. Sum the two tails and cap at 1 if the events can overlap.
inline double cdf(double x){return 0.5*erfc(-x/sqrt(2.0));}
Rates estimate(const Case& c,const Cycles& m,bool keep){
    int p=c.p,q=c.q;
    double A=(p+(c.kind[0]=='S'?1:-1))/2,B=(q+(c.kind[1]=='S'?1:-1))/2;
    Rates f{};
    if(!keep){
        double mu=A*B/q,sigma=sqrt(A*(B/q)*(1-B/q)*(q-A)/(q-1));
        for(int i=0;i<4;i++){
            double shift=widths[i]*A/p*B/q*(q-B)/(q-1);
            f[i]=min(1.,cdf((c.low+.5+shift-mu)/sigma)+cdf((mu+shift+.5-c.high)/sigma));
        }
        return f;
    }
    auto tail=[&](int count,bool upper){
        double mu=A/p*count;
        double sd=sqrt(mu*(1-A/p)*(p-count)/(p-1));
        double gap=upper?mu-c.high+.5:c.low+.5-mu;
        return sd>0?cdf(gap/sd):double(gap>=0);
    };
    int v=accumulate(m.b.begin(),m.b.begin()+p,0);
    int up[4]={},down[4]={},base[4]={v,v,v,v};
    for(int l=0;l<q;l+=256){
        int r=min(q,l+256),u=0,d=0;
        for(int y=l;y<r;y++){ u+=m.delta[y]>0; d+=m.delta[y]<0; }
        v+=u-d;
        for(int i=0;i<4;i++){
            up[i]+=u;
            down[i]+=d;
            if(r==q || r%widths[i]==0){
                int len=(r-1)%widths[i]+1;
                f[i]+=len*min(1.,tail(base[i]-down[i],false)+tail(base[i]+up[i],true));
                base[i]=v; up[i]=down[i]=0;
            }
        }
    }
    for(double& x:f) x/=q;
    return f;
}
