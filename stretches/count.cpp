#include "fold.hpp"

template<int W> Totals answer(const Case& c,int k){
    Cycles m(c);
    if(k==1) return folded<W,2,false>(c,m);
    if(k==2) return folded<W,2,true>(c,m);
    return folded<W,1,false>(c,m);
}
int main(){
    Case c;
    int method;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high>>method){
        auto a=(c.e==10?answer<512>(c,method):answer<1024>(c,method));
        cout<<a.sparse<<' '<<a.dense<<' '<<a.bypass<<' '<<a.individual<<endl;
    }
}
