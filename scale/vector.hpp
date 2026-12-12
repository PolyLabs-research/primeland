#pragma once
#include "common.hpp"
#include "../tails/support.hpp"
#include <immintrin.h>

// Exhaustive reference. Generate masks independently from ordered products.
// At a fixed y, advance 64 adjacent p phases simultaneously.
template<int batch> Answer exhaustive(const Case& c){
    int p=c.p,q=c.q,centre=(c.low+c.high)/2;
    auto a=support(p,c.n),b=support(q,c.n);
    Bits packed(a,p,2*p),other(b,q,p);
    vector<U> phase(p+q);
    vector<signed char> delta(q);
    for(int y=0;y<q;y++) delta[y]=b[(y+p)%q]-b[y];
    for(int i=0;i<p+q;i++) phase[i]=packed.word(i%p);
    vector<int> initial(p),end(p);
    I sparse=0,dense=0;
    #pragma omp parallel for
    for(int d=0;d<p;d++){
        int x=0;
        for(int i=0;i<p;i+=64) x+=__builtin_popcountll(packed.word(d+i)&other.v[i/64]);
        initial[d]=x;
    }
    // The unused bits in the last word of 'other' are zero. Work on
    // differences from the centre so 16-bit lanes suffice. Check range
    // before every tile of at most 8192 one-unit steps.
    assert(abs(c.low-centre)<32768 && abs(c.high-centre)<32768);
    __m512i low=_mm512_set1_epi16(c.low-centre),high=_mm512_set1_epi16(c.high-centre);
    __m512i ones=_mm512_set1_epi16(1);
    #pragma omp parallel for reduction(+:sparse,dense)
    for(int first=0;first<p;first+=batch){
        alignas(64) int16_t buffer[batch]={},lo[64],hi[64];
        int len=min(batch,p-first);
        for(int i=0;i<len;i++){
            assert(abs(initial[first+i]-centre)<=24000);
            buffer[i]=initial[first+i]-centre;
        }
        for(int l=0;l<q;l+=8192) for(int j=0;j<len;j+=64){
            int d=first+j,n=min(64,len-j);
            auto rel=buffer+j;
            int r=min(q,l+8192);
            __m512i x=_mm512_load_si512(rel),z=_mm512_load_si512(rel+32);
            __m512i sx=_mm512_setzero_si512(),sz=sx,hx=sx,hz=sx;
            for(int y=l;y<r;y++){
                U use=phase[d+y];
                __m512i inc=_mm512_set1_epi16(delta[y]);
                sx=_mm512_mask_add_epi16(sx,_mm512_cmple_epi16_mask(x,low),sx,ones);
                sz=_mm512_mask_add_epi16(sz,_mm512_cmple_epi16_mask(z,low),sz,ones);
                hx=_mm512_mask_add_epi16(hx,_mm512_cmpge_epi16_mask(x,high),hx,ones);
                hz=_mm512_mask_add_epi16(hz,_mm512_cmpge_epi16_mask(z,high),hz,ones);
                x=_mm512_mask_add_epi16(x,__mmask32(use),x,inc);
                z=_mm512_mask_add_epi16(z,__mmask32(use>>32),z,inc);
            }
            _mm512_store_si512(rel,x); _mm512_store_si512(rel+32,z);
            _mm512_store_si512(lo,sx); _mm512_store_si512(lo+32,sz);
            _mm512_store_si512(hi,hx); _mm512_store_si512(hi+32,hz);
            for(int i=0;i<n;i++){
                assert(abs(rel[i])<=24000);
                sparse+=lo[i];
                dense+=hi[i];
            }
        }
        for(int i=0;i<len;i++) end[first+i]=centre+buffer[i];
    }
    for(int d=0;d<p;d++) assert(end[d]==initial[(d+q)%p]);
    return {0,sparse,dense};
}
