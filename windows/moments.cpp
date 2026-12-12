// Exact second moments over all cyclic starts for raw windows of width 64.
#include "windows.hpp"
#include <iostream>
#include <string>
constexpr int K=64;
using Triple=array<I,3>;
array<Triple,K> local_corr(const Local& part){
    auto w=part.w;
    for(int i=0;i<K;i++) w.push_back(part.w[i%part.p]);
    array<Triple,K> out{};
    for(int d=0;d<K;d++){
        I mm=0,cc=0,mc=0;
        for(int j=0;j<part.p;j++){
            int u=w[j],v=w[j+d];
            mm+=u*v;
            cc+=(u!=0)*(v!=0);
            mc+=u*(v!=0);
        }
        out[d]={mm,cc,mc};
    }
    return out;
}
int main(){
    int p,q;
    I n;
    while(cin>>p>>q>>n){
        Problem s(I(p)*q,n);
        auto a=local_corr(s.a),b=local_corr(s.b);
        Triple sum{};
        for(int d=0;d<K;d++)
            for(int i=0;i<3;i++) sum[i]+=(d?2:1)*(K-d)*a[d][i]*b[d][i];
        cout<<K*(p-1LL)*(q-1)<<' '<<K*s.length;
        for(auto v:sum) cout<<' '<<v;
        cout<<'\n';
    }
}
