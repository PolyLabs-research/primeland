#pragma once
#include "../choose/predict.hpp"
#include "../choose/fit.hpp"

// x=origin+tq+y. Reversal keeps one row and pairs all other rows.
struct Origin {
    int a,b;
    explicit Origin(const Case& c){
        int x=1-(c.p+c.q)/2;
        a=(x%c.p+c.p)%c.p;
        b=(x%c.q+c.q)%c.q;
    }
};

struct Totals {
    I sparse=0,dense=0,bypass=0,refine=0,individual=0;
};

struct MapEntry {
    int offset,falls;
};

// For each net value, store the largest possible fall in the low
// 16 bits and the largest possible rise above the entry count in the rest.
struct PrefixMap {
    vector<MapEntry> entries;
    vector<unsigned> limits;
    void build(const Cycles& m,int q,int width){
        entries.reserve((q+width-1)/width);
        limits.reserve(q+1);
        vector<int> f(width+1);
        for(int l=0;l<q;l+=width){
            int count=0;
            for(int y=l;y<min(q,l+width);y++){
                int s=m.delta[y];
                if(!s) continue;
                f[count+1]=f[count]+(s<0);
                count++;
            }
            entries.push_back({int(limits.size()),f[count]});
            for(int h=0;h<=count;h++)
                limits.push_back(f[count-h] | ((h-f[h])<<16));
        }
    }
};

// At rises select a, at falls select its complement, elsewhere select 0.
// One population count across these selected bits gives net change + falls.
template<int Width>
inline int agreements(const unsigned char* row,const U* rise,const U* fall){
    auto sum=_mm512_setzero_si512();
    for(int k=0;k<Width/512;k++){
        auto a=_mm512_loadu_si512(row+64*k);
        auto u=_mm512_loadu_si512(rise+8*k);
        auto d=_mm512_loadu_si512(fall+8*k);
        auto z=_mm512_ternarylogic_epi64(a,u,d,0xca);
        sum=_mm512_add_epi64(sum,_mm512_popcnt_epi64(z));
    }
    return _mm512_reduce_add_epi64(sum);
}
template<int Width>
inline int both_signs(const unsigned char* row,const U* rise,const U* fall){
    if constexpr(Width<=2048) return changes<Width>(row,rise,fall);
    else return changes<2048>(row,rise,fall)+changes<2048>(row+256,rise+32,fall+32);
}

// Ordinary block, then pieces of 64, then individual starts when needed.
template<int W>
inline void block(const Case& c,const Cycles& m,const unsigned char* row,
                  const U* rise,const U* fall,int d,int y,int& x,Totals& z){
    int counts=changes<W>(row+y/8,rise+y/64,fall+y/64);
    int up=counts&65535,down=counts>>16;
    if(x-down>c.low && x+up<c.high){
        x+=up-down;
        return;
    }
    int end=min(c.q,y+W),next=x+up-down;
    z.refine+=end-y;
    for(int u=y;u<end;u+=64){
        U word;
        __builtin_memcpy(&word,row+u/8,sizeof(word));
        int inc=__builtin_popcountll(word&rise[u/64]);
        int dec=__builtin_popcountll(word&fall[u/64]);
        int len=min(end-u,64),lower=x-dec,upper=x+inc;
        if(upper<=c.low) z.sparse+=len;
        else if(lower>=c.high) z.dense+=len;
        else if(lower<=c.low||upper>=c.high){
            z.individual+=len;
            int cur=x;
            for(int i=u;i<u+len;i++){
                z.sparse+=cur<=c.low;
                z.dense+=cur>=c.high;
                cur+=m.a[d+i]*m.delta[i];
            }
            assert(cur==x+inc-dec);
        }
        x+=inc-dec;
    }
    assert(x==next);
}

template<int W,int K,bool use_map>
Totals folded(const Case& c,Cycles& m){
    constexpr int G=W*K;
    const int p=c.p,q=c.q,rows=(p+1)/2,groups=(q+G-1)/G;
    Origin origin(c);
    rotate(m.b.begin(),m.b.begin()+origin.b,m.b.end());
    rotate(m.delta.begin(),m.delta.begin()+origin.b,m.delta.end());
    PrefixMap map;
    if constexpr(use_map) map.build(m,q,G);
    vector<unsigned char> masks[8];
    for(int s=0;s<8;s++){
        auto& v=masks[s];
        v.resize(p/8+G/8*groups+2);
        for(int i=s;i<p+q;i++) v[(i-s)/8]|=m.a[i]<<((i-s)%8);
    }
    vector<U> rise(G/64*groups),fall(G/64*groups);
    for(int y=0;y<q;y++){
        if(m.delta[y]>0) rise[y/64]|=U(1)<<(y%64);
        if(m.delta[y]<0) fall[y/64]|=U(1)<<(y%64);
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
                if constexpr(K==1){
                    block<W>(c,m,row,rise.data(),fall.data(),d,y,x,z);
                }else{
                    int down,up,net;
                    if constexpr(use_map){
                        int h=agreements<G>(row+y/8,rise.data()+y/64,fall.data()+y/64);
                        auto e=map.entries[y/G];
                        unsigned bounds=map.limits[e.offset+h];
                        down=bounds&65535;
                        up=bounds>>16;
                        net=h-e.falls;
                    }else{
                        int counts=both_signs<G>(row+y/8,rise.data()+y/64,fall.data()+y/64);
                        down=counts>>16; up=counts&65535;
                        net=up-down;
                    }
                    int end=min(q,y+G);
                    if(x-down>c.low && x+up<c.high){
                        z.bypass+=end-y;
                        x+=net;
                    }else{
                        int next=x+net;
                        for(int u=y;u<end;u+=W)
                            block<W>(c,m,row,rise.data(),fall.data(),d,u,x,z);
                        assert(x==next);
                    }
                }
            }
            if(t==0){ single_lo=z.sparse; single_hi=z.dense; }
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
