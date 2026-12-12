#pragma once
#include "fold.hpp"

// A three-integer summary for each group, no table lookup keyed by net change.
struct Gate { int falls,lower,upper; };
inline Gate gate(const Case& c,const int* f,int m){
    int falls=f[m],rises=m-falls;
    return {falls,c.low+f[rises],c.high-(falls-f[falls])};
}

template<int W> Totals endpoints(const Case& c,Cycles& m){
    constexpr int G=2*W;
    const int p=c.p,q=c.q,rows=(p+1)/2,groups=(q+G-1)/G;
    Origin origin(c);
    rotate(m.b.begin(),m.b.begin()+origin.b,m.b.end());
    rotate(m.delta.begin(),m.delta.begin()+origin.b,m.delta.end());
    vector<unsigned char> masks[8];
    for(int s=0;s<8;s++){
        auto& v=masks[s];
        v.resize(p/8+G/8*groups+2);
        for(int i=s;i<p+q;i++) v[(i-s)/8]|=m.a[i]<<((i-s)%8);
    }
    vector<U> rise(G/64*groups),fall(G/64*groups);
    vector<Gate> gates(groups);
    int f[G+1]={};
    for(int i=0;i<groups;i++){
        int count=0;
        for(int y=i*G;y<min(q,(i+1)*G);y++){
            int sign=m.delta[y];
            if(sign==0) continue;
            (sign>0?rise:fall)[y/64]|=U(1)<<(y%64);
            f[count+1]=f[count]+(sign<0);
            count++;
        }
        gates[i]=gate(c,f,count);
    }
    Totals result;
    #pragma omp parallel
    {
        Totals z;
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        int l=I(k)*rows/n,r=I(k+1)*rows/n;
        auto phase=[&](int t){return int((I(t)*q+origin.a)%p);};
        auto start=[&](int t){return inner_product(m.b.begin(),m.b.begin()+p,m.a.begin()+phase(t),0);};
        int x=start(l);
        I single_lo=0,single_hi=0;
        for(int t=l;t<r;t++){
            int d=phase(t);
            const unsigned char* row=masks[d%8].data()+d/8;
            for(int y=0;y<q;y+=G){
                Gate v=gates[y/G];
                int next=x+agreements<G>(row+y/8,rise.data()+y/64,fall.data()+y/64)-v.falls;
                int end=min(q,y+G);
                if(min(x,next)>v.lower && max(x,next)<v.upper){
                    z.bypass+=end-y;
                    x=next;
                }else{
                    block<W>(c,m,row,rise.data(),fall.data(),d,y,x,z);
                    if(y+W<q) block<W>(c,m,row,rise.data(),fall.data(),d,y+W,x,z);
                    assert(x==next);
                }
            }
            if(!t){ single_lo=z.sparse; single_hi=z.dense; }
        }
        assert(x==start(r));
        #pragma omp critical
        {
            result.sparse+=2*z.sparse-single_lo;
            result.dense+=2*z.dense-single_hi;
            result.bypass+=z.bypass;
            result.refine+=z.refine;
            result.individual+=z.individual;
        }
    }
    return result;
}
