#include "predict.hpp"
#include "../scale/packed.hpp"
#include "../scale/vector.hpp"
#include "fit.hpp"
#include <random>
using Clock=chrono::steady_clock;
constexpr array<const char*,7> names={"256","512","1024","2048","size","cycle","prior"};

int main(){
    mt19937 rng(40608699);
    Case c;
    cout<<"id,rep,order,method,width,prediction,split,individual,sparse,dense,choice_s,total_s"<<endl;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        assert(c.p>2048 && c.p<c.q && c.q<3000000 && c.high-c.low>64);
        Answer ref=exhaustive<1024>(c);
        cout<<c.id<<",-1,-1,scan,0,0,0,0,"<<ref.sparse<<','<<ref.dense<<",0,0"<<endl;
        array<int,7> order={0,1,2,3,4,5,6};
        shuffle(order.begin(),order.end(),rng);
        for(int rep=0;rep<3;rep++){
            if(rep==1) reverse(order.begin(),order.end());
            if(rep==2) shuffle(order.begin(),order.end(),rng);
            for(int j=0;j<int(order.size());j++){
                int method=order[j];
                double overhead=0,pred=-1;
                int w=512;
                Result a;
                auto begin=Clock::now();
                if(method==6){
                    auto z=packed<true>(c);
                    a={z.sparse,z.dense,I(c.p)*c.q-z.clear-z.whole,-1};
                }else{
                    Cycles m(c);
                    if(method<4) w=widths[method];
                    else{
                        auto t=Clock::now();
                        auto rates=estimate(c,m,method==5);
                        int k=choose(c.p,c.q,rates);
                        w=widths[k];
                        pred=rates[k];
                        overhead=chrono::duration<double>(Clock::now()-t).count();
                    }
                    a=execute(c,m,w);
                }
                double elapsed=chrono::duration<double>(Clock::now()-begin).count();
                assert(a.sparse==ref.sparse && a.dense==ref.dense);
                cout<<c.id<<','<<rep<<','<<j<<','<<names[method]<<','<<w<<','<<fixed<<setprecision(10)
                    <<pred<<','<<a.split<<','<<a.individual<<','<<a.sparse<<','<<a.dense<<','<<overhead<<','<<elapsed<<endl;
            }
        }
    }
}
