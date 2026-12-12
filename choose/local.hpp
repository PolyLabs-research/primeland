#pragma once
#include "predict.hpp"
#include "fit.hpp"

struct Span { int begin,end,width; };
vector<Span> spans(const Case& c,const Cycles& m){
    constexpr int length=8192;
    const int p=c.p,q=c.q;
    const double prob=double((p+(c.kind[0]=='S'?1:-1))/2)/p;
    auto tail=[&](int k,bool upper){
        double mean=k*prob;
        double sd=sqrt(mean*(1-prob)*(p-k)/(p-1));
        double gap=upper?mean-c.high+.5:c.low+.5-mean;
        return sd>0?cdf(gap/sd):double(gap>=0);
    };
    vector<Span> out;
    int v=accumulate(m.b.begin(),m.b.begin()+p,0);
    for(int first=0;first<q;first+=length){
        int last=min(q,first+length);
        int up[33]={},down[33]={};
        for(int i=0;i<last-first;i+=256){
            int j=i/256;
            int u=up[j],d=down[j];
            for(int y=first+i;y<min(first+i+256,last);y++){
                u+=m.delta[y]>0;
                d+=m.delta[y]<0;
            }
            up[j+1]=u;
            down[j+1]=d;
        }
        Rates rates{};
        for(int k=0;k<4;k++){
            int w=widths[k];
            for(int i=0;i<last-first;i+=w){
                int j=i/256,len=min(w,last-first-i),end=j+(len+255)/256;
                // Relative to v at the start of this stretch, remove
                // all falls through the end and add only earlier rises.
                int lo=v+up[j]-down[end],hi=v+up[end]-down[j];
                rates[k]+=len*min(1.,tail(lo,false)+tail(hi,true));
            }
            rates[k]/=last-first;
        }
        int w=widths[choose(p,q,rates)];
        if(!out.empty() && out.back().width==w) out.back().end=last;
        else out.push_back({first,last,w});
        int k=(last-first+255)/256;
        v+=up[k]-down[k];
    }
    return out;
}

// Specialise the same inner loop for each contiguous run of one width.
template<int W> inline void segment(const Case& c,const Cycles& m,Span s,
    const unsigned char* row,const U* rise,const U* fall,int d,int& x,Result& a){
    for(int y=s.begin;y<s.end;y+=W){
        int sums=changes<W>(row+y/8,rise+y/64,fall+y/64);
        int up=sums&65535,down=sums>>16;
        int end=min(s.end,y+W);
        if(x-down>c.low && x+up<c.high){
            x+=up-down;
            continue;
        }
        int next=x+up-down;
        a.split+=end-y;
        for(int u=y;u<end;u+=64){
            U word;
            __builtin_memcpy(&word,row+u/8,sizeof(word));
            int inc=__builtin_popcountll(word&rise[u/64]);
            int dec=__builtin_popcountll(word&fall[u/64]);
            int len=min(end-u,64),lower=x-dec,upper=x+inc;
            if(upper<=c.low) a.sparse+=len;
            else if(lower>=c.high) a.dense+=len;
            else if(lower<=c.low||upper>=c.high){
                a.individual+=len;
                int z=x;
                for(int i=u;i<u+len;i++){
                    a.sparse+=z<=c.low;
                    a.dense+=z>=c.high;
                    z+=m.a[d+i]*m.delta[i];
                }
                assert(z==x+inc-dec);
            }
            x+=inc-dec;
        }
        assert(x==next);
    }
}

Result variable(const Case& c,const Cycles& m,const vector<Span>& plan){
    if(plan.size()==1) return execute(c,m,plan.front().width);
    int p=c.p,q=c.q;
    vector<unsigned char> masks[8];
    for(int s=0;s<8;s++){
        auto& v=masks[s];
        v.resize((p+q)/8+257);
        for(int i=s;i<p+q;i++) v[(i-s)/8]|=m.a[i]<<((i-s)%8);
    }
    vector<U> rise(q/64+33),fall(q/64+33);
    for(int y=0;y<q;y++){
        if(m.delta[y]>0) rise[y/64]|=U(1)<<(y%64);
        if(m.delta[y]<0) fall[y/64]|=U(1)<<(y%64);
    }
    Result count{};
    #pragma omp parallel
    {
        Result a{};
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        int l=I(k)*p/n,r=I(k+1)*p/n;
        auto start=[&](int t){
            return inner_product(m.b.begin(),m.b.begin()+p,m.a.begin()+I(t)*q%p,0);
        };
        int x=start(l);
        for(int t=l;t<r;t++){
            int d=I(t)*q%p;
            const unsigned char* row=masks[d%8].data()+d/8;
            for(Span s:plan){
                switch(s.width){
                    case 256: segment<256>(c,m,s,row,rise.data(),fall.data(),d,x,a); break;
                    case 512: segment<512>(c,m,s,row,rise.data(),fall.data(),d,x,a); break;
                    case 1024: segment<1024>(c,m,s,row,rise.data(),fall.data(),d,x,a); break;
                    case 2048: segment<2048>(c,m,s,row,rise.data(),fall.data(),d,x,a); break;
                    default: assert(false);
                }
            }
        }
        assert(x==start(r));
        #pragma omp critical
        {
            count.sparse+=a.sparse;
            count.dense+=a.dense;
            count.individual+=a.individual;
            count.split+=a.split;
        }
    }
    return count;
}
