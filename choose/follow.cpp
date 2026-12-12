#include "local.hpp"
#include <random>
using Clock=chrono::steady_clock;

int main(){
    Case c;
    mt19937 rng(1024512);
    const char* names[]={"band","cycle","local"};
    cout<<"id,rep,method,spans,first_width,split,individual,sparse,dense,choice_s,total_s"<<endl;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        array<int,3> order={0,1,2};
        shuffle(order.begin(),order.end(),rng);
        Result check{};
        for(int rep=0;rep<3;rep++){
            for(int pos=0;pos<3;pos++){
                int method=order[(pos+rep)%3],runs=1,w=c.e==10?512:1024;
                auto begin=Clock::now();
                double decision=0;
                Result a;
                {
                    Cycles m(c);
                    if(method==2){
                        auto t=Clock::now();
                        auto plan=spans(c,m);
                        runs=plan.size(); w=plan[0].width;
                        decision=chrono::duration<double>(Clock::now()-t).count();
                        a=variable(c,m,plan);
                    }else{
                        if(method==1){
                            auto t=Clock::now();
                            w=widths[choose(c.p,c.q,estimate(c,m,true))];
                            decision=chrono::duration<double>(Clock::now()-t).count();
                        }
                        a=execute(c,m,w);
                    }
                }
                double seconds=chrono::duration<double>(Clock::now()-begin).count();
                if(!rep&&!pos) check=a;
                assert(a.sparse==check.sparse && a.dense==check.dense && a.individual==check.individual);
                cout<<c.id<<','<<rep<<','<<names[method]<<','<<runs<<','<<w<<','<<a.split<<','
                    <<a.individual<<','<<a.sparse<<','<<a.dense<<','<<fixed<<setprecision(10)
                    <<decision<<','<<seconds<<endl;
            }
        }
    }
}
