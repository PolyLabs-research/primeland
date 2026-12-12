#include "endpoint.hpp"
#include <random>
using Clock=chrono::steady_clock;
template<int W> Totals run_case(const Case& c,int k){
    Cycles m(c);
    if(k==0) return folded<W,1,false>(c,m);
    if(k==1) return folded<W,2,false>(c,m);
    if(k==2) return folded<W,2,true>(c,m);
    return endpoints<W>(c,m);
}
int main(){
    Case c;
    mt19937 rng(1094414917);
    const char* labels[]={"fold","two","map2","end"};
    cout<<"id,rep,order,method,sparse,dense,bypass,refine,individual,seconds"<<endl;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        array<int,4> seq={0,1,2,3};
        shuffle(seq.begin(),seq.end(),rng);
        Totals ref;
        for(int rep=0;rep<4;rep++) for(int j=0;j<4;j++){
            int k=seq[(j+rep)%4];
            auto t=Clock::now();
            auto z=c.e==10?run_case<512>(c,k):run_case<1024>(c,k);
            double sec=chrono::duration<double>(Clock::now()-t).count();
            if(!j&&!rep) ref=z;
            assert(z.sparse==ref.sparse && z.dense==ref.dense);
            cout<<c.id<<','<<rep<<','<<j<<','<<labels[k]<<','<<z.sparse<<','<<z.dense<<','
                <<z.bypass<<','<<z.refine<<','<<z.individual<<','<<fixed<<setprecision(9)<<sec<<endl;
        }
    }
}
