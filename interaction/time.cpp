// One worker. Rebuild both local tables separately for every measurement.
#include <bits/stdc++.h>
#include <omp.h>
namespace calc {
#include "bigger.cpp"
}
using namespace std;
using calc::I;
using calc::Wide;
using calc::Local;
using calc::Sum;
using Clock=chrono::steady_clock;

int choose(int p){
    assert(p>=40000 && p<110000);
    vector<I> phi(p),prod(p,1);
    iota(phi.begin(),phi.end(),0);
    for(int r=2;r<p;r++) if(phi[r]==r)
        for(int b=r;b<p;b+=r){
            phi[b]-=phi[b]/r;
            prod[b]*=1-r;
        }
    vector<Wide> v(p);
    I s=I(p)*(p-1)*(2*p-1)/6;
    v[1]=Wide(s)*s;
    for(I b=2;b<p;b++){
        I n=(p-1)/b,t=n*(n+1);
        I A=2*n*p*p-I(p)*b*t;
        I C=b*t*(2*n+1)/3-I(p)*t;
        I U=(2*b*b*phi[b]+b*prod[b])/6;
        v[b]=v[b-1]+Wide(phi[b])*A*(A+b*C)+Wide(U)*C*C;
        assert(v[b]>v[b-1]);
    }
    return lower_bound(v.begin(),v.end(),(4*v.back()+4)/5)-v.begin();
}

Sum limited(const Local& a,const Local& b,int cut){
    vector<vector<int>> factors(cut+1);
    for(int i=2;i<=cut;i++) if(factors[i].empty())
        for(int k=i;k<=cut;k+=i) factors[k].push_back(i);
    vector<int> skip(cut+1);
    Sum ans;
    for(int v=1;v<=cut;v++){
        for(int r:factors[v]) for(int u=r;u<v;u+=r) skip[u]=v;
        for(int u=1;u<=(v==1?1:v-1);u++) if(skip[u]!=v)
            ans.add(Wide(a.at(u,v))*b.at(u,v),calc::weight(a.r,u,v));
    }
    return ans;
}

int main(){
    int p,q,rep,shorter;
    while(cin>>p>>q>>rep>>shorter){
        auto start=Clock::now();
        Local a(p),b(q);
        auto ready=Clock::now();
        int cut=shorter?choose(p):p-1;
        Sum sum=shorter?limited(a,b,cut):calc::exact(a,b);
        auto done=Clock::now();
        cout<<p<<" "<<q<<" "<<rep<<" "<<shorter<<" "<<cut<<" "
            <<chrono::duration_cast<chrono::microseconds>(ready-start).count()<<" "
            <<chrono::duration_cast<chrono::microseconds>(done-ready).count()<<" "<<sum.show()<<endl;
    }
}
