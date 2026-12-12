#pragma once
#include "batch.hpp"

// Reserve only the histogram bins reachable before the next reduction.
static Hist narrow(const Case& c,int batch){
    Cycles m(c);
    const int p=c.p,q=c.q,first=q+(1-p)/2,len=q/2+1;
    rotate(m.b.begin(),m.b.begin()+first%q,m.b.end());
    rotate(m.delta.begin(),m.delta.begin()+first%q,m.delta.end());
    Bits a(m.a,p,2*p+len+64),b(m.b,q,p);
    vector<U> words(p+max(p,len));
    for(int i=0;i<int(words.size());i++) words[i]=a.word(i);
    auto groups=partition_edges(m.delta,len);
    const int count=groups.size(),limit=min(batch,count);
    unique_ptr<Entry[]> table(new Entry[size_t(limit)*256]);
    Hist total(p+1);
    #pragma omp parallel
    {
        const int k=omp_get_thread_num(),n=omp_get_num_threads();
        const int l=I(p)*k/n,r=I(p)*(k+1)/n;
        vector<int> current(r-l);
        vector<unsigned> bins;
        for(int i=l;i<r;i++){
            int v=0;
            for(int j=0;j<p;j+=64) v+=__builtin_popcountll(words[i+j]&b.v[j/64]);
            current[i-l]=v;
        }
        #pragma omp critical
        for(int v:current) total[v]--;
        // No single 32-bit lane can receive more than this many
        // contributions: (local phases) * groups * 64.
        int cap=min<I>(limit,UINT32_MAX/(64*I(1+(p-1)/n)));
        assert(cap>=1);
        for(int start=0;start<count;start+=cap){
            int size=min(cap,count-start);
            #pragma omp for schedule(static)
            for(int j=0;j<size;j++)
                build_tile(groups[start+j],m.delta.data(),table.get()+256*j);

            int lo=p,hi=0;
            for(int v:current){ lo=min(lo,v); hi=max(hi,v); }
            if(current.empty()) lo=hi=0;
            lo=max(0,lo-8*size);
            hi=min(p,hi+8*size);
            // Eight padded bins on either side for unaligned AVX2 writes.
            int stride=hi-lo+17;
            bins.assign(4*stride,0);
            for(int j=0;j<size;j++){
                const auto& g=groups[start+j];
                const U* data=words.data()+l+g.pos;
                const Entry* base=table.get()+256*j;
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
            #pragma omp critical
            for(int i=0;i<=hi-lo;i++){
                I sum=I(bins[8+i])+bins[stride+8+i]+bins[2*stride+8+i]+bins[3*stride+8+i];
                total[lo+i]+=2*sum;
            }
            #pragma omp barrier
        }
    }
    return total;
}
