#pragma once
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
#include "../workers/independent.hpp"
#pragma GCC diagnostic pop
#include <atomic>
#include <cmath>
#include <string>

enum class Policy { Fixed, Taper, Rate, Learn };

struct alignas(64) Feedback{
    atomic<double> recent{0};
    double speed[3]{};
    int chunks=0,phases=0,shortened=0,small=0,large=0;
    double busy=0;
    static constexpr int options[3]={1024,2048,3072};

    int propose(Policy policy,const Feedback* team,int n) const{
        if(policy==Policy::Rate && chunks){
            double sum=0;
            int active=0;
            for(int i=0;i<n;i++){
                double v=team[i].recent.load(memory_order_relaxed);
                if(v>0){sum+=v; active++;}
            }
            double ratio=recent.load(memory_order_relaxed)*active/sum;
            return clamp(int(round(8*ratio)),4,24)*128;
        }
        if(policy==Policy::Learn){
            for(int i=0;i<3;i++) if(speed[i]==0) return options[i];
            return options[max_element(speed,speed+3)-speed];
        }
        return 1024;
    }

    void record(int count,int want,double seconds){
        ++chunks;
        phases+=count;
        shortened+=count<want;
        small+=count<1024;
        large+=count>1024;
        busy+=seconds;
        double v=count/max(1e-9,seconds);
        auto smooth=[v](double old){return old?0.65*old+0.35*v:v;};
        recent.store(smooth(recent.load(memory_order_relaxed)),memory_order_relaxed);
        if(count==want)
            for(int i=0;i<3;i++) if(count==options[i]) speed[i]=smooth(speed[i]);
    }
};

// Only the successful claimant owns [begin,end). Estimates can be stale
// without affecting coverage. The final range is clipped at p.
struct alignas(64) Queue{
    atomic<int> next{0};
    bool claim(int p,int n,int want,bool taper,int& begin,int& end){
        begin=next.load(memory_order_relaxed);
        while(begin<p){
            int left=p-begin;
            int cap=taper?max(256,(left/(2*n*128))*128):want;
            end=begin+min({want,cap,left});
            if(next.compare_exchange_weak(begin,end,memory_order_relaxed)) return true;
        }
        return false;
    }
};

struct Trace{
    int workers=0;
    unique_ptr<Feedback[]> team;
};

inline Hist queued(const Case& c,Policy policy,Trace& stats){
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
    stats.team=make_unique<Feedback[]>(omp_get_max_threads());
    #pragma omp parallel
    {
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        if(!k) stats.workers=n;
        Feedback& self=stats.team[k];
        Workspace work;
        for(;;){
            int l,r,want=self.propose(policy,stats.team.get(),n);
            if(!tasks.claim(p,n,want,policy!=Policy::Fixed,l,r)) break;
            assert(l>=0 && l<r && r<=p && I(r-l)*cap*64<=UINT32_MAX);
            double start=omp_get_wtime();
            work.scan<Mode::Private>(l,r,p,words.data(),b,groups,m.delta.data(),nullptr,cap);
            self.record(r-l,want,omp_get_wtime()-start);
        }
        #pragma omp critical
        work.totals.merge(total);
    }
    assert(tasks.next.load()==p);
    return total;
}
