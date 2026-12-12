#include "predict.hpp"
#include <random>
using Clock=chrono::steady_clock;
int main(){
    Case c;
    mt19937 rng(359238);
    cout<<"id,rep,width,keep,size,split,sparse,dense,individual,seconds"<<endl;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        Cycles pre(c);
        auto keep=estimate(c,pre,true),size=estimate(c,pre,false);
        array<int,4> order={0,1,2,3};
        shuffle(order.begin(),order.end(),rng);
        for(int rep=0;rep<(c.e==12?1:2);rep++){
            for(int i:order){
                auto start=Clock::now();
                Result a=execute(c,Cycles(c),widths[i]);
                double t=chrono::duration<double>(Clock::now()-start).count();
                cout<<c.id<<','<<rep<<','<<widths[i]<<fixed<<setprecision(10)<<','<<keep[i]<<','<<size[i]
                    <<','<<a.split<<','<<a.sparse<<','<<a.dense<<','<<a.individual<<','<<t<<endl;
            }
            reverse(order.begin(),order.end());
        }
    }
}
