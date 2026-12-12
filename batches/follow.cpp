#include "narrow.hpp"
#define main original_driver
#include "engine.cpp"
#undef main

int main(int argc,char** argv){
    if(argc!=2) return 2;
    string name=argv[1];
    if(name!="narrow" && name!="prior" && name!="256") return 2;
    Case c;
    if(!(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high)) return 2;
    auto t=chrono::steady_clock::now();
    Hist h=name=="prior"?grouped<true>(c):name=="256"?batched(c,256):narrow(c,256);
    auto elapsed=chrono::duration<double>(chrono::steady_clock::now()-t).count();
    cout<<fixed<<setprecision(9)<<elapsed<<' '<<peak_kib()<<'\n';
    for(int x=0;x<=c.p;x++) if(h[x]) cout<<x<<' '<<h[x]<<'\n';
    return 0;
}
