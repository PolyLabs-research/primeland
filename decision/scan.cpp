// Small integer experiment. All inputs are products of two distinct odd
// primes of 20 or 24 bits, with product width 40 or 48 respectively.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>

using U=uint64_t;
constexpr int depth=12032, K=8, choices=K*(K-1)/2;
constexpr int prime[K]={23,29,31,37,41,43,47,53};
struct Result { unsigned factor, visits, tests, choice; };

struct Mask {
    unsigned mod,step;
    bool square[64];
    U rows[64][64];
    void build(int r){
        mod=r;
        step=128%r;
        std::fill(square,square+64,false);
        for(int i=0;i<r;i++) square[i*i%r]=true;
        for(int n=0;n<r;n++) for(int x=0;x<r;x++){
            U w=0;
            for(int i=0;i<64;i++){
                int m=x+2*i;
                if(square[(m*m+r-n)%r]) w|=U(1)<<i;
            }
            rows[n][x]=w;
        }
    }
};
static Mask table[65];
static unsigned left[choices],right[choices];
extern "C" void setup(){
    for(int m:{64,9,5,7,11,13,17,19}) table[m].build(m);
    for(int m:prime) table[m].build(m);
    int k=0;
    for(int a=0;a<K;a++) for(int b=a+1;b<K;b++){
        left[k]=a;right[k++]=b;
    }
}

static inline U root(U x){
    U z=std::sqrt(double(x));
    if(z*z>x) z--;
    if((z+1)*(z+1)<=x) z++;
    return z;
}
struct Window {
    U m,parity;
    const U *a,*b,*c,*d,*e,*f,*g;
    Window(U n) {
        U s=root(n);
        m=s+unsigned(s*s<n);
        m+=unsigned((m&1)!=((n&3)==1));
        parity=table[64].rows[n%64][m%64];
        a=table[9].rows[n%9]; b=table[5].rows[n%5]; c=table[7].rows[n%7];
        d=table[11].rows[n%11];e=table[13].rows[n%13];f=table[17].rows[n%17];g=table[19].rows[n%19];
    }
    U base(U x) const {
        return parity&a[x%9]&b[x%5]&c[x%7]&d[x%11]&e[x%13]&f[x%17]&g[x%19];
    }
};
template<int r> static inline unsigned bit(U n,int i){
    return unsigned(table[r].square[n%r])<<i;
}
static inline unsigned code(U n){
    return bit<23>(n,0)|bit<29>(n,1)|bit<31>(n,2)|bit<37>(n,3)
          |bit<41>(n,4)|bit<43>(n,5)|bit<47>(n,6)|bit<53>(n,7);
}

template<int a,int b> static Result pair_scan(U n,unsigned k) {
    Window w(n);
    auto u=table[a].rows[n%a],v=table[b].rows[n%b];
    unsigned tests=0;
    for(unsigned i=0;i<depth;i+=64){
        U x=w.m+2*i;
        U mask=w.base(x)&u[x%a]&v[x%b];
        while(mask){
            unsigned j=__builtin_ctzll(mask); mask&=mask-1;
            U m=x+2*j, delta=m*m-n, t=root(delta);
            ++tests;
            if(t*t==delta) return {unsigned(m-t),i+j+1,tests,k};
        }
    }
    return {0,depth,tests,k};
}

template<int a,int b> static Result dispatch(U n,unsigned k){
    if(k==0) return pair_scan<prime[a],prime[b]>(n,0);
    if constexpr(b+1<K) return dispatch<a,b+1>(n,k-1);
    else if constexpr(a+2<K) return dispatch<a+1,a+2>(n,k-1);
    else __builtin_unreachable();
}
static Result all_scan(U n) {
    Window w(n);
    unsigned tests=0;
    const U *r[K];
    for(int j=0;j<K;j++) r[j]=table[prime[j]].rows[n%prime[j]];
    for(unsigned i=0;i<depth;i+=64){
        U x=w.m+2*i;
        U mask=w.base(x);
        if(!mask) continue;
        mask&=r[0][x%23]&r[1][x%29];
        if(!mask) continue;
        mask&=r[2][x%31]&r[3][x%37];
        if(!mask) continue;
        mask&=r[4][x%41]&r[5][x%43];
        if(!mask) continue;
        mask&=r[6][x%47]&r[7][x%53];
        while(mask){
            unsigned j=__builtin_ctzll(mask); mask&=mask-1;
            U m=x+2*j, delta=m*m-n, t=root(delta);
            ++tests;
            if(t*t==delta) return {unsigned(m-t),i+j+1,tests,choices};
        }
    }
    return {0,depth,tests,choices};
}

// The same selector binary and pair kernels serve all four dynamic routes.
extern "C" void scan(const U* n,unsigned count,int mode,const uint8_t* policy,Result* out){
    for(unsigned i=0;i<count;i++){
        U x=n[i];
        if(mode==0) out[i]=pair_scan<23,29>(x,0);
        else if(mode==5) out[i]=all_scan(x);
        else{
            unsigned k=policy[code(x)];
            assert(k<choices);
            out[i]=dispatch<0,1>(x,k);
            out[i].choice=k;
        }
    }
}

// Counterfactual measurements, never part of an online decision. Walk the
// common survivors once and count which optional pairs would pass each one.
extern "C" void audit(const U* inputs,unsigned count,unsigned* out){
    for(unsigned i=0;i<count;i++,out+=choices+5){
        U n=inputs[i];
        Window w(n);
        std::fill(out,out+choices+5,0);
        out[0]=code(n);out[1]=depth;
        for(unsigned block=0;block<depth;block+=64){
            U x=w.m+2*block,mask=w.base(x);
            while(mask){
                int off=__builtin_ctzll(mask);
                mask&=mask-1;
                U m=x+2*off,delta=m*m-n;
                unsigned pass=0;
                for(int j=0;j<K;j++)pass|=unsigned(table[prime[j]].square[delta%prime[j]])<<j;
                out[3]++;
                out[4]+=(pass==255);
                for(int k=0;k<choices;k++)
                    out[k+5]+=((pass>>left[k])&(pass>>right[k])&1u);
                U t=root(delta);
                if(t*t==delta){
                    assert(pass==255);
                    out[1]=block+off+1;out[2]=unsigned(m-t);
                    goto finished;
                }
            }
        }
        finished:;
    }
}
