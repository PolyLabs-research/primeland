#pragma once
// The build imports the published Group, Entry and grouped<true> verbatim.
#include "previous.hpp"
#include <fstream>
#include <memory>
#include <stdexcept>
static_assert(sizeof(Entry)==16);

struct Tile {
    int pos,stop,low;
    U select;
};

static vector<Tile> partition_edges(const vector<int>& delta,int len){
    vector<Tile> tiles;
    for(int t=0;t<len;){
        int k=0,end=t,low=0;
        U sel=0;
        while(end<len && end-t<64 && k<8){
            if(delta[end]){
                sel|=U(1)<<(end-t);
                low+=delta[end]<0;
                k++;
            }
            end++;
        }
        low-=delta[end-1]<0;
        tiles.push_back({t,end,low,sel});
        t=end;
    }
    return tiles;
}

static void build_tile(const Tile& g,const int* delta,Entry* out){
    int k=0,loc[8],sign[8];
    for(U edges=g.select;edges;edges&=edges-1){
        int j=__builtin_ctzll(edges);
        loc[k]=j;
        sign[k++]=delta[g.pos+j];
    }
    for(int code=0;code<(1<<k);code++){
        int x=g.low,last=0;
        U h=0;
        for(int i=0;i<k;i++) if(code>>i&1){
            assert(0<=x && x<8);
            h+=U(loc[i]+1-last)<<(x*8);
            last=loc[i]+1;
            x+=sign[i];
        }
        int rest=g.stop-g.pos-last;
        if(rest){
            assert(0<=x && x<8);
            h+=U(rest)<<(x*8);
        }
        out[code]={h,x-g.low};
    }
}

// Zero batch size is the all-at-once parallel control.
static Hist batched(const Case& c,int batch){
    Cycles m(c);
    const int p=c.p,q=c.q,first=q+(1-p)/2,len=q/2+1;
    rotate(m.b.begin(),m.b.begin()+first%q,m.b.end());
    rotate(m.delta.begin(),m.delta.begin()+first%q,m.delta.end());
    Bits a(m.a,p,2*p+len+64),b(m.b,q,p);
    vector<U> words(p+max(p,len));
    for(int i=0;i<int(words.size());i++) words[i]=a.word(i);
    auto groups=partition_edges(m.delta,len);
    const int count=groups.size(),limit=batch?min(batch,count):count;
    unique_ptr<Entry[]> table(new Entry[size_t(limit)*256]);
    Hist total(p+1);
    #pragma omp parallel
    {
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        int l=p*k/n,r=p*(k+1)/n;
        vector<int> current(r-l);
        Hist sums(p+1);
        int stride=p+24;
        vector<unsigned> bins(4*stride);
        for(int i=l;i<r;i++){
            int v=0;
            for(int j=0;j<p;j+=64) v+=__builtin_popcountll(words[i+j]&b.v[j/64]);
            current[i-l]=v;
            sums[v]--;
        }
        auto flush=[&](){
            for(int j=0;j<4;j++) for(int x=0;x<=p;x++)
                sums[x]+=2*I(bins[j*stride+8+x]);
            fill(bins.begin(),bins.end(),0);
        };
        I pending=0;
        for(int first_tile=0;first_tile<count;first_tile+=limit){
            int size=min(limit,count-first_tile);
            // The implicit barrier publishes every table before the first use.
            #pragma omp for schedule(static)
            for(int j=0;j<size;j++)
                build_tile(groups[first_tile+j],m.delta.data(),table.get()+256*j);
            for(int j=0;j<size;j++){
                const auto& g=groups[first_tile+j];
                if(pending+I(r-l)*64>UINT32_MAX){ flush(); pending=0; }
                pending+=I(r-l)*64;
                const U* data=words.data()+l+g.pos;
                const Entry* base=table.get()+256*j;
                for(int i=0;i<r-l;i++){
                    const auto& e=base[_pext_u64(data[i],g.select)];
                    int v=current[i];
                    current[i]=v+e.change;
                    auto* dest=reinterpret_cast<__m256i*>(bins.data()+(i%4)*stride+8+v-g.low);
                    auto add=_mm256_cvtepu8_epi32(_mm_cvtsi64_si128(e.counts));
                    _mm256_storeu_si256(dest,_mm256_add_epi32(_mm256_loadu_si256(dest),add));
                }
            }
            // No builder may overwrite a slot while another worker is reading it.
            #pragma omp barrier
        }
        flush();
        #pragma omp critical
        for(int x=0;x<=p;x++) total[x]+=sums[x];
    }
    return total;
}
