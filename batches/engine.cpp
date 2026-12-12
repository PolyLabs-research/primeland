#include "batch.hpp"

static long peak_kib(){
    ifstream status("/proc/self/status");
    string field;
    while(status>>field){
        if(field=="VmHWM:"){
            long mem;
            if(status>>mem) return mem;
        }
        getline(status,field);
    }
    throw runtime_error("Linux peak RSS unavailable");
}

int main(int argc,char** argv){
    if(argc!=2) return 2;
    string name=argv[1];
    Case c;
    if(!(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high)) return 2;
    int batch=name=="full"?0:name=="prior"?-1:stoi(name);
    assert(batch>=-1 && batch<=65536);
    auto t=chrono::steady_clock::now();
    Hist h=batch<0?grouped<true>(c):batched(c,batch);
    auto elapsed=chrono::duration<double>(chrono::steady_clock::now()-t).count();
    cout<<fixed<<setprecision(9)<<elapsed<<' '<<peak_kib()<<'\n';
    for(int x=0;x<=c.p;x++) if(h[x]) cout<<x<<' '<<h[x]<<'\n';
}
