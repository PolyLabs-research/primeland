#include "queue.hpp"
#define main previous_engine
#include "../batches/engine.cpp"
#undef main

int main(int argc,char** argv){
    if(argc!=2 && argc!=3) return 2;
    Case c;
    if(!(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high)) return 2;
    string name=argv[1];
    Policy policy;
    if(name=="rate") policy=Policy::Rate;
    else if(name=="learn") policy=Policy::Learn;
    else if(name=="fixed") policy=Policy::Fixed;
    else if(name=="taper") policy=Policy::Taper;
    else return 2;
    Trace stats;
    auto start=chrono::steady_clock::now();
    Hist h=queued(c,policy,stats);
    double t=chrono::duration<double>(chrono::steady_clock::now()-start).count();
    cout<<fixed<<setprecision(9)<<t<<' '<<peak_kib()<<'\n';
    for(int i=0;i<=c.p;i++) if(h[i]) cout<<i<<' '<<h[i]<<'\n';
    if(argc==3){
        ofstream out(argv[2]);
        for(int k=0;k<stats.workers;k++){
            auto& w=stats.team[k];
            out<<k<<','<<w.phases<<','<<w.chunks<<','<<w.shortened<<','
               <<w.small<<','<<w.large<<','<<fixed<<setprecision(9)<<w.busy<<'\n';
        }
        if(!out.good()) return 2;
    }
    return 0;
}
