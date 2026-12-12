#pragma once
#include "common.hpp"
#include <immintrin.h>

// Exact interval enclosure using the actual signs of 512 successive changes.
// The last block includes zero padding. The step to the next row is included
// in the enclosure, but its destination is counted only in the next row.
template<bool refine> Answer packed(const Case& c){
    int p=c.p,q=c.q,blocks=(q+511)/512;
    Cycles m(c);
    // Pack the p mask in each of eight byte alignments so any phase can
    // be read in a single unaligned vector load per block.
    vector<unsigned char> masks[8];
    for(int s=0;s<8;s++){
        auto& v=masks[s];
        v.resize(p/8+64*blocks+2);
        for(int i=s;i<p+q;i++) v[(i-s)/8]|=m.a[i]<<((i-s)%8);
    }
    vector<U> rise(8*blocks),fall(8*blocks);
    for(int y=0;y<q;y++){
        if(m.delta[y]>0) rise[y/64]|=U(1)<<(y%64);
        if(m.delta[y]<0) fall[y/64]|=U(1)<<(y%64);
    }
    I clear=0,sparse=0,dense=0,whole=0;
    #pragma omp parallel reduction(+:clear,sparse,dense,whole)
    {
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        int l=I(k)*p/n,r=I(k+1)*p/n;
        auto start=[&](int t){
            return inner_product(m.b.begin(),m.b.begin()+p,m.a.begin()+I(t)*q%p,0);
        };
        int x=start(l);
        for(int t=l;t<r;t++){
            int d=I(t)*q%p;
            const unsigned char* row=masks[d%8].data()+d/8;
            for(int i=0;i<blocks;i++){
                __m512i a=_mm512_loadu_si512(row+64*i);
                __m512i pos=_mm512_popcnt_epi64(_mm512_and_si512(a,_mm512_loadu_si512(rise.data()+8*i)));
                __m512i neg=_mm512_popcnt_epi64(_mm512_and_si512(a,_mm512_loadu_si512(fall.data()+8*i)));
                // Two totals in one horizontal sum. Each fits in 10 bits.
                auto both=_mm512_or_si512(pos,_mm512_slli_epi64(neg,16));
                int sums=_mm512_reduce_add_epi64(both);
                int up=sums&65535,down=sums>>16;
                int y0=512*i,y1=min(q,y0+512);
                if(x-down>c.low && x+up<c.high){
                    clear+=y1-y0;
                    x+=up-down;
                }else if constexpr(refine){
                    // Retry with the same enclosure on each word. The row
                    // pointer need not be naturally aligned, so use memcpy.
                    int next=x+up-down;
                    for(int u=y0;u<y1;u+=64){
                        U word;
                        __builtin_memcpy(&word,row+u/8,sizeof(word));
                        int inc=__builtin_popcountll(word&rise[u/64]);
                        int dec=__builtin_popcountll(word&fall[u/64]);
                        int n=min(y1-u,64),lower=x-dec,upper=x+inc;
                        if(lower>c.low && upper<c.high) clear+=n;
                        else if(upper<=c.low){ sparse+=n; whole+=n; }
                        else if(lower>=c.high){ dense+=n; whole+=n; }
                        else{
                            int z=x;
                            for(int y=u;y<u+n;y++){
                                sparse+=z<=c.low;
                                dense+=z>=c.high;
                                z+=m.a[d+y]*m.delta[y];
                            }
                            assert(z==x+inc-dec);
                        }
                        x+=inc-dec;
                    }
                    assert(x==next);
                }else{
                    int next=x+up-down;
                    for(int y=y0;y<y1;y++){
                        sparse+=x<=c.low;
                        dense+=x>=c.high;
                        x+=m.a[d+y]*m.delta[y];
                    }
                    assert(x==next);
                }
            }
        }
        assert(x==start(r));
    }
    return {clear,sparse,dense,whole};
}
