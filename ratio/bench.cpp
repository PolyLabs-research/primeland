#include "../scale/common.hpp"
using Clock=chrono::steady_clock;
static Clock::time_point split;
static I fallback;
#include "reference.hpp"
#include "blocks.hpp"

int main(){
    Case c;
    cout<<"id,clear,whole,individual,after512,sparse,dense,scan_setup,scan_s,rule_setup,rule_s,scan_first"<<endl;
    int order=0;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        assert(c.p>512 && c.q>=c.p+512 && c.q<3000000 && gcd(c.p,c.q)==1);
        Answer a{},b{};
        double setup[2],total[2];
        for(int k=0;k<2;k++){
            int which=(order+k)%2;
            auto t=Clock::now();
            if(which) b=packed<true>(c);
            else a=exhaustive<1024>(c);
            auto elapsed=Clock::now()-t;
            setup[which]=chrono::duration<double>(split-t).count();
            total[which]=chrono::duration<double>(elapsed).count();
            assert(0<setup[which] && setup[which]<total[which]);
        }
        assert(a.sparse==b.sparse && a.dense==b.dense);
        I size=I(c.p)*c.q,individual=size-b.clear-b.whole;
        assert(individual>=0 && individual+b.whole<=fallback && b.whole<=a.sparse+a.dense);
        cout<<c.id<<','<<b.clear<<','<<b.whole<<','<<individual<<','<<fallback<<','
            <<b.sparse<<','<<b.dense<<fixed<<setprecision(9);
        for(int j:{0,1}) cout<<','<<setup[j]<<','<<total[j];
        cout<<','<<(order%2==0)<<endl;
        order++;
    }
}
