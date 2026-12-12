#include "queue.hpp"
#include <random>

static void feedback_test(){
    Feedback rates[3];
    rates[0].record(1024,1024,0.25);
    rates[1].record(1024,1024,0.5);
    rates[2].record(1024,1024,1.0);
    int fastest=rates[0].propose(Policy::Rate,rates,3);
    int middle=rates[1].propose(Policy::Rate,rates,3);
    int slowest=rates[2].propose(Policy::Rate,rates,3);
    assert(fastest>middle && middle>slowest && slowest>=512 && fastest<=3072);
    Feedback f;
    for(int s:Feedback::options){
        assert(f.propose(Policy::Learn,&f,1)==s);
        f.record(s,s,s==2048?0.25:1.0);
    }
    assert(f.propose(Policy::Learn,&f,1)==2048);
    for(int k=0;k<12;k++) f.record(2048,2048,4.0);
    assert(f.propose(Policy::Learn,&f,1)==3072);
}

static void coverage(){
    for(int n:{1,3,8}) for(int size:{1,3,255,256,257,511,1024,2048,8191,15331,1000003}){
        Queue q;
        vector<int> seen(size);
        #pragma omp parallel num_threads(n)
        {
            std::mt19937 rng(33107+omp_get_thread_num());
            int lo,hi;
            while(q.claim(size,n,(4+rng()%21)*128,true,lo,hi)){
                assert(0<=lo && lo<hi && hi<=size && hi-lo<=3072);
                for(int i=lo;i<hi;i++){
                    #pragma omp atomic update
                    seen[i]++;
                }
            }
        }
        assert(all_of(seen.begin(),seen.end(),[](int x){return x==1;}));
    }
}

int main(){
    feedback_test();
    coverage();
    Case c;
    int cases=0;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        auto expected=histogram<0>(c);
        for(int n:{1,5}){
            omp_set_num_threads(n);
            for(auto mode:{Policy::Fixed,Policy::Taper,Policy::Rate,Policy::Learn}){
                Trace report;
                assert(queued(c,mode,report)==expected);
                int total=0;
                for(int i=0;i<report.workers;i++) total+=report.team[i].phases;
                assert(total==c.p);
            }
        }
        cases++;
    }
    cout<<cases<<" direct histogram checks at four policies and two worker counts passed\n";
}
