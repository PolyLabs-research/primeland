#pragma once
#include "../adaptive/queue.hpp"

// Reuse the previous end rule, per-chunk timer and scan. Keep each
// worker's progress local until the final merge.
struct alignas(64) Totals {
    Feedback measured;
    int widest=0;
    int full_phases=0;
};
struct Summary {
    int team=0, groups=0, chunks=0, widest=0, full=0, full_phases=0;
    double busy=0;
};

constexpr int max_request=131072;
static_assert(I(max_request)*256*64<=UINT32_MAX);

inline Hist wide(const Case& c,int width,Summary& s){
    assert(1<=width && width<=max_request);
    const int p=c.p,q=c.q,first=q+(1-p)/2,len=q/2+1;
    Cycles m(c);
    rotate(m.b.begin(),m.b.begin()+first%q,m.b.end());
    rotate(m.delta.begin(),m.delta.begin()+first%q,m.delta.end());
    Bits a(m.a,p,2*p+len+64),b(m.b,q,p);
    vector<U> words(p+max(p,len));
    for(int i=0;i<int(words.size());i++) words[i]=a.word(i);
    auto groups=partition_edges(m.delta,len);
    int cap=min(256,int(groups.size()));
    Hist total(p+1);
    Queue tasks;
    s={};
    s.groups=groups.size();
    auto stats=make_unique<Totals[]>(omp_get_max_threads());
    #pragma omp parallel
    {
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        if(!k) s.team=n;
        auto& worker=stats[k];
        Workspace work;
        int l,r;
        while(tasks.claim(p,n,width,true,l,r)){
            assert(0<=l && l<r && r<=p && I(r-l)*cap*64<=UINT32_MAX);
            double start=omp_get_wtime();
            work.scan<Mode::Private>(l,r,p,words.data(),b,groups,m.delta.data(),nullptr,cap);
            worker.measured.record(r-l,width,omp_get_wtime()-start);
            worker.widest=max(worker.widest,r-l);
            if(r-l==width) worker.full_phases+=width;
        }
        #pragma omp critical
        work.totals.merge(total);
    }
    int phases=0;
    for(int i=0;i<s.team;i++){
        const auto& a=stats[i];
        phases+=a.measured.phases;
        s.chunks+=a.measured.chunks;
        s.widest=max(s.widest,a.widest);
        s.full+=a.measured.chunks-a.measured.shortened;
        s.full_phases+=a.full_phases;
        s.busy+=a.measured.busy;
    }
    assert(phases==p && tasks.next.load()==p);
    return total;
}
