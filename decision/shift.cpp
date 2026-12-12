#include "scan.cpp"

// If bit i records b(i mod r), both shifts agree wherever they overlap.
static inline U next_word(U w,unsigned r,unsigned k) {
    return (w>>k)|(w<<(r-k));
}
template<unsigned R> static inline U initial(U n,U m){
    return table[R].rows[n%R][m%R];
}
extern "C" bool verify_word(){
    unsigned count=0;
    for(unsigned r=3;r<64;r++) if(table[r].mod){
        count++;
        for(unsigned n=0;n<r;n++) for(unsigned m=0;m<r;m++){
            if(next_word(table[r].rows[n][m],r,64%r)!=table[r].rows[n][(m+128)%r])
                return false;
        }
    }
    return count==15;
}
template<bool fixed,bool shared> static Result shifted(U n,unsigned k){
    Window w(n);
    unsigned u=fixed?23:prime[left[k]],v=fixed?29:prime[right[k]];
    U l=table[u].rows[n%u][w.m%u],h=table[v].rows[n%v][w.m%v];
    unsigned du=64%u,dv=64%v;
    U a=w.a[w.m%9],b=w.b[w.m%5],c=w.c[w.m%7],d=w.d[w.m%11],
      e=w.e[w.m%13],f=w.f[w.m%17],g=w.g[w.m%19];
    unsigned tests=0;
    for(unsigned i=0;i<depth;i+=64){
        U x=w.m+2*i;
        U common=shared?(w.parity&a&b&c&d&e&f&g):w.base(x);
        U mask=common&l&h;
        while(mask){
            unsigned j=__builtin_ctzll(mask);
            mask&=mask-1;
            U m=x+2*j,delta=m*m-n,t=root(delta);
            tests++;
            if(t*t==delta)return {unsigned(m-t),i+j+1,tests,k};
        }
        l=next_word(l,u,du);h=next_word(h,v,dv);
        if constexpr(shared){
            a=next_word(a,9,64%9);b=next_word(b,5,64%5);c=next_word(c,7,64%7);
            d=next_word(d,11,64%11);e=next_word(e,13,64%13);
            f=next_word(f,17,64%17);g=next_word(g,19,64%19);
        }
    }
    return {0,depth,tests,k};
}

extern "C" void more(const U* n,unsigned count,int mode,const uint8_t* policy,Result* out){
    if(mode<=2) return scan(n,count,mode,policy,out);
    for(unsigned i=0;i<count;i++){
        U x=n[i];
        if(mode==3){
            unsigned k=policy[i];
            assert(k<choices);
            out[i]=dispatch<0,1>(x,k);
            out[i].choice=k;
        }else if(mode==4) out[i]=shifted<true,true>(x,0);
        else if(mode==7) out[i]=shifted<true,false>(x,0);
        else out[i]=shifted<false,true>(x,policy[code(x)]);
    }
}
