#include "predict.hpp"
#include "fit.hpp"
using Clock=chrono::steady_clock;

int main(){
    Case c;
    cout<<"id,rep,order,method,width,choice_s,total_s,sparse,dense,individual"<<endl;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        for(int rep=0;rep<8;rep++) for(int order=0;order<2;order++){
            bool keep=(rep+order+c.id)%2;
            Result result;
            int w;
            double cost;
            auto begin=Clock::now();
            {
                Cycles masks(c);
                auto t=Clock::now();
                w=widths[choose(c.p,c.q,estimate(c,masks,keep))];
                cost=chrono::duration<double>(Clock::now()-t).count();
                result=execute(c,masks,w);
            }
            double elapsed=chrono::duration<double>(Clock::now()-begin).count();
            cout<<c.id<<','<<rep<<','<<order<<','<<(keep?"cycle":"size")<<','<<w<<','
                <<fixed<<setprecision(10)<<cost<<','<<elapsed<<','<<result.sparse<<','
                <<result.dense<<','<<result.individual<<endl;
        }
    }
}
