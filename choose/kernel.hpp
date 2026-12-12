#pragma once
#include "../scale/common.hpp"
#include <immintrin.h>

// The 512 and 64 step rule from scale/packed.hpp with a variable first width.
// Form a 16-bit field per sign, so one reduction gives both counts.
template<int W>
inline int changes(const unsigned char* row,const U* rise,const U* fall){
    if constexpr(W==256){
        auto a=_mm256_loadu_si256((const __m256i*)row);
        auto u=_mm256_popcnt_epi64(_mm256_and_si256(a,_mm256_loadu_si256((const __m256i*)rise)));
        auto d=_mm256_popcnt_epi64(_mm256_and_si256(a,_mm256_loadu_si256((const __m256i*)fall)));
        auto v=_mm256_or_si256(u,_mm256_slli_epi64(d,16));
        auto sum=_mm_add_epi64(_mm256_castsi256_si128(v),_mm256_extracti128_si256(v,1));
        return _mm_cvtsi128_si64(sum)+_mm_extract_epi64(sum,1);
    }else{
        static_assert(W==512||W==1024||W==2048);
        auto up=_mm512_setzero_si512(),down=up;
        for(int j=0;j<W/512;j++){
            auto a=_mm512_loadu_si512(row+64*j);
            auto u=_mm512_and_si512(a,_mm512_loadu_si512(rise+8*j));
            auto d=_mm512_and_si512(a,_mm512_loadu_si512(fall+8*j));
            up=_mm512_add_epi64(up,_mm512_popcnt_epi64(u));
            down=_mm512_add_epi64(down,_mm512_popcnt_epi64(d));
        }
        return _mm512_reduce_add_epi64(_mm512_or_si512(up,_mm512_slli_epi64(down,16)));
    }
}

struct Result { I sparse,dense,individual,split; };
template<int W> Result solve(const Case& c,const Cycles& m){
    int p=c.p,q=c.q,blocks=(q+W-1)/W;
    vector<unsigned char> masks[8];
    for(int s=0;s<8;s++){
        auto& v=masks[s];
        v.resize(p/8+(W/8)*blocks+2);
        for(int i=s;i<p+q;i++) v[(i-s)/8]|=m.a[i]<<((i-s)%8);
    }
    vector<U> rise(W/64*blocks),fall(W/64*blocks);
    for(int y=0;y<q;y++){
        if(m.delta[y]>0) rise[y/64]|=U(1)<<(y%64);
        if(m.delta[y]<0) fall[y/64]|=U(1)<<(y%64);
    }
    I individual=0,sparse=0,dense=0,split=0;
    #pragma omp parallel reduction(+:individual,sparse,dense,split)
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
            for(int y0=0;y0<q;y0+=W){
                int sums=changes<W>(row+y0/8,rise.data()+y0/64,fall.data()+y0/64);
                int up=sums&65535,down=sums>>16;
                int y1=min(q,y0+W);
                if(x-down>c.low && x+up<c.high){
                    x+=up-down;
                    continue;
                }
                int next=x+up-down;
                split+=y1-y0;
                for(int u=y0;u<y1;u+=64){
                    U word;
                    __builtin_memcpy(&word,row+u/8,sizeof(word));
                    int inc=__builtin_popcountll(word&rise[u/64]);
                    int dec=__builtin_popcountll(word&fall[u/64]);
                    int len=min(y1-u,64),lower=x-dec,upper=x+inc;
                    if(upper<=c.low) sparse+=len;
                    else if(lower>=c.high) dense+=len;
                    else if(lower<=c.low||upper>=c.high){
                        individual+=len;
                        int z=x;
                        for(int y=u;y<u+len;y++){
                            sparse+=z<=c.low;
                            dense+=z>=c.high;
                            z+=m.a[d+y]*m.delta[y];
                        }
                        assert(z==x+inc-dec);
                    }
                    x+=inc-dec;
                }
                assert(x==next);
            }
        }
        assert(x==start(r));
    }
    return {sparse,dense,individual,split};
}

Result execute(const Case& c,const Cycles& m,int w){
    if(w==256) return solve<256>(c,m);
    if(w==512) return solve<512>(c,m);
    if(w==1024) return solve<1024>(c,m);
    assert(w==2048);
    return solve<2048>(c,m);
}
