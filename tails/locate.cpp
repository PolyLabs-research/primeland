// Choose residues using only q's local cycle, then check every actual start.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#include <string>
#include <sstream>
#include "support.hpp"
using namespace std;
using I=int64_t;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
struct Job{int id,e,p,q;string kind; I n;int low,high;};

string score(Job j){
    int p=j.p,q=j.q;
    auto b=support(q,j.n);
    vector<int> sum(q),delta(q),order(q);
    int count=accumulate(b.begin(),b.begin()+p,0);
    for(int i=0;i<q;i++){
        sum[i]=count;
        delta[i]=b[(i+p)%q]-b[i];
        count+=delta[i];
    }
    vector<int> flag(q);
    for(int sign:{1,-1}){
        iota(order.begin(),order.end(),0);
        auto lt=[&](int x,int y){
            if(sum[x]!=sum[y]) return sign*sum[x]<sign*sum[y];
            return x<y;
        };
        nth_element(order.begin(),order.begin()+q/100,order.end(),lt);
        for(int i=0;i<q/100;i++) flag[order[i]]|=(sign==1?1:2);
    }
    auto a=support(p,j.n);
    int n=inner_product(a.begin(),a.end(),b.begin(),0);
    const int initial=n;
    I lo=0,hi=0,gotlo=0,gothi=0;
    for(I start=0;start<I(p)*q;start+=p){
        int y=start%q;
        for(int i=0;i<p;i++){
            if(n<=j.low){++lo; gotlo+=flag[y]&1;}
            if(n>=j.high){++hi; gothi+=flag[y]>>1;}
            n+=a[i]*delta[y];
            if(++y==q)y=0;
        }
    }
    assert(n==initial);
    ostringstream out;
    out<<j.id<<' '<<lo<<' '<<gotlo<<' '<<hi<<' '<<gothi<<'\n';
    return out.str();
}
int main(){
    Job j;
    vector<Job> jobs;
    while(cin>>j.id>>j.e>>j.p>>j.q>>j.kind>>j.n>>j.low>>j.high) jobs.push_back(j);
    assert(cin.eof() && jobs.size()==72);
    vector<string> out(jobs.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=int(jobs.size())-1;i>=0;i--) out[i]=score(jobs[i]);
    for(auto& s:out) cout<<s;
}
