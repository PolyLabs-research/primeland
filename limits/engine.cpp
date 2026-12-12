#include "wide.hpp"
#define main previous_engine
#include "../batches/engine.cpp"
#undef main

int main(int argc,char** argv){
    if(argc!=2) return 2;
    int width=stoi(argv[1]);
    Case c;
    if(!(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high)) return 2;
    if(width<1 || width>max_request || c.p<3 || c.q<=c.p || c.q>4194304) return 2;
    Summary s;
    auto start=chrono::steady_clock::now();
    Hist h=wide(c,width,s);
    double t=chrono::duration<double>(chrono::steady_clock::now()-start).count();
    cout<<fixed<<setprecision(9)<<t<<' '<<peak_kib()<<' '<<s.team<<' '<<s.groups<<' '
        <<s.chunks<<' '<<s.widest<<' '<<s.full<<' '<<s.full_phases<<' '<<s.busy<<'\n';
    for(int x=0;x<=c.p;x++) if(h[x]) cout<<x<<' '<<h[x]<<'\n';
}
