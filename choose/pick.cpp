#include "predict.hpp"
#include "fit.hpp"

// Receive validated prime pairs and integer cutoffs from pick.py.
int main(){
    Case c;
    int count;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high>>count){
        Cycles m(c);
        Rates rates=estimate(c,m,true);
        int w=widths[choose(c.p,c.q,rates)];
        cout<<w;
        for(auto value:rates) cout<<' '<<fixed<<setprecision(10)<<value;
        if(count){
            Result r=execute(c,m,w);
            cout<<' '<<r.sparse<<' '<<r.dense<<' '<<r.split<<' '<<r.individual;
        }
        cout<<endl;
    }
}
