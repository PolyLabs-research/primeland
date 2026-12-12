#pragma once
#include "../batches/narrow.hpp"

// Codes [0,bit) leave this edge and all later ones inactive. Adding
// the edge shifts just the suffix following it by one count.
inline void extend_table(const Tile& g,const int* delta,Entry* out){
    out[0]={U(g.stop-g.pos)<<(8*g.low),0};
    int bit=1;
    for(U mask=g.select;mask;mask&=mask-1,bit*=2){
        int pos=g.pos+__builtin_ctzll(mask);
        int sign=delta[pos],rest=g.stop-pos-1;
        if(rest){
            for(int i=0;i<bit;i++){
                Entry e=out[i];
                int x=g.low+e.change;
                e.counts-=U(rest)<<(8*x);
                e.counts+=U(rest)<<(8*(x+sign));
                out[bit+i]={e.counts,e.change+sign};
            }
        }else{
            for(int i=0;i<bit;i++)
                out[bit+i]={out[i].counts,out[i].change+sign};
        }
    }
}

struct LocalTotals{
    vector<I> sums;
    int first=0;

    // The mirror correction is signed. Keep only the union of the
    // reachable intervals, with some spare space so growth is infrequent.
    I* cover(int lo,int hi){
        int end=first+int(sums.size());
        if(sums.empty() || lo<first || hi>=end){
            int left=lo-512,right=hi+513;
            if(!sums.empty()){
                left=min(first,left);
                right=max(end,right);
            }
            vector<I> next(right-left);
            copy(sums.begin(),sums.end(),next.begin()+(sums.empty()?0:first-left));
            sums.swap(next);
            first=left;
        }
        return sums.data()+(lo-first);
    }

    void merge(Hist& total) const{
        int lo=max(0,first),hi=min(int(total.size()),first+int(sums.size()));
        for(int v=lo;v<hi;v++) total[v]+=sums[v-first];
    }
};

enum class Mode { Late, Fast, Private };

struct Workspace{
    vector<int> current;
    vector<unsigned> bins;
    LocalTotals totals;
    alignas(64) Entry scratch[256];

    void initialise(int l,int r,int p,const U* words,const Bits& b){
        current.resize(r-l);
        int low=p,high=0;
        for(int i=l;i<r;i++){
            int v=0;
            for(int j=0;j<p;j+=64)
                v+=__builtin_popcountll(words[i+j]&b.v[j/64]);
            current[i-l]=v;
            low=min(low,v);
            high=max(high,v);
        }
        if(l<r){
            I* acc=totals.cover(low,high);
            for(int v:current) acc[v-low]--;
        }
    }

    // With shared tables every thread executes the same sequence of
    // batches, including threads that own no phases. Private batches have
    // no OpenMP work-sharing directives and can be scheduled independently.
    template<Mode mode>
    void scan(int l,int r,int p,const U* words,const Bits& b,const vector<Tile>& groups,
              const int* delta,Entry* shared,int cap){
        initialise(l,r,p,words,b);
        int count=groups.size();
        for(int start=0;start<count;start+=cap){
            int size=min(cap,count-start);
            if constexpr(mode!=Mode::Private){
                #pragma omp for schedule(static)
                for(int j=0;j<size;j++){
                    if constexpr(mode==Mode::Late)
                        build_tile(groups[start+j],delta,shared+256*j);
                    else
                        extend_table(groups[start+j],delta,shared+256*j);
                }
            }
            int lo=p,hi=0;
            for(int v:current){ lo=min(lo,v); hi=max(hi,v); }
            if(current.empty()) lo=hi=0;
            lo=max(0,lo-8*size);
            hi=min(p,hi+8*size);
            int stride=hi-lo+17;
            bins.assign(4*stride,0);
            for(int j=0;j<size;j++){
                const Tile& g=groups[start+j];
                const Entry* base;
                if constexpr(mode==Mode::Private){
                    extend_table(g,delta,scratch);
                    base=scratch;
                }else{
                    base=shared+256*j;
                }
                const U* data=words+l+g.pos;
                for(int i=0;i<r-l;i++){
                    const auto& e=base[_pext_u64(data[i],g.select)];
                    int v=current[i];
                    current[i]=v+e.change;
                    int offset=(i%4)*stride+8+(v-lo)-g.low;
                    auto* dest=reinterpret_cast<__m256i*>(bins.data()+offset);
                    auto add=_mm256_cvtepu8_epi32(_mm_cvtsi64_si128(e.counts));
                    _mm256_storeu_si256(dest,_mm256_add_epi32(_mm256_loadu_si256(dest),add));
                }
            }
            I* acc=totals.cover(lo,hi);
            for(int i=0;i<=hi-lo;i++){
                I sum=I(bins[8+i])+bins[stride+8+i]+bins[2*stride+8+i]+bins[3*stride+8+i];
                acc[i]+=2*sum;
            }
            if constexpr(mode!=Mode::Private){
                #pragma omp barrier
            }
        }
    }
};

template<Mode mode>
Hist independent(const Case& c,int chunk=0){
    const int p=c.p,q=c.q,first=q+(1-p)/2,len=q/2+1;
    Cycles m(c);
    rotate(m.b.begin(),m.b.begin()+first%q,m.b.end());
    rotate(m.delta.begin(),m.delta.begin()+first%q,m.delta.end());
    Bits a(m.a,p,2*p+len+64),b(m.b,q,p);
    vector<U> words(p+max(p,len));
    for(int i=0;i<int(words.size());i++) words[i]=a.word(i);
    auto groups=partition_edges(m.delta,len);
    int limit=min(256,int(groups.size()));
    unique_ptr<Entry[]> shared;
    if constexpr(mode!=Mode::Private) shared.reset(new Entry[256*limit]);
    Hist total(p+1);
    assert(chunk>=0 && (chunk==0 || mode==Mode::Private));
    #pragma omp parallel
    {
        Workspace w;
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        int width=chunk?min(chunk,p):1+(p-1)/n;
        int cap=min<I>(limit,UINT32_MAX/(64*I(width)));
        assert(cap>0);
        if(chunk){
            #pragma omp for schedule(dynamic,1) nowait
            for(int l=0;l<p;l+=chunk)
                w.scan<mode>(l,min(l+chunk,p),p,words.data(),b,groups,m.delta.data(),shared.get(),cap);
        }else{
            w.scan<mode>(I(p)*k/n,I(p)*(k+1)/n,p,words.data(),b,groups,m.delta.data(),shared.get(),cap);
        }
        #pragma omp critical
        w.totals.merge(total);
    }
    return total;
}
