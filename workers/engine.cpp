#include "independent.hpp"
#define main published_driver
#include "../batches/engine.cpp"
#undef main

static Hist evaluate(const Case& c,const string& name){
    if(name=="prior") return grouped<true>(c);
    if(name=="bounded") return narrow(c,256);
    if(name=="late") return independent<Mode::Late>(c);
    if(name=="fast") return independent<Mode::Fast>(c);
    if(name=="private") return independent<Mode::Private>(c);
    int chunk=stoi(name);
    if(chunk<=0 || chunk>65536) throw invalid_argument("Invalid chunk size");
    return independent<Mode::Private>(c,chunk);
}

int main(int argc,char** argv){
    if(argc!=2) return 2;
    Case c;
    if(!(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high)) return 2;
    auto t=chrono::steady_clock::now();
    Hist h=evaluate(c,argv[1]);
    auto elapsed=chrono::duration<double>(chrono::steady_clock::now()-t).count();
    cout<<fixed<<setprecision(9)<<elapsed<<' '<<peak_kib()<<'\n';
    for(int x=0;x<=c.p;x++) if(h[x]) cout<<x<<' '<<h[x]<<'\n';
}
