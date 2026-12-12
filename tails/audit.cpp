// Independent all-start census from ordered pairs. At width p, the leaving
// and entering positions agree modulo p, so only q's occupancy can change.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <vector>
using namespace std;
using I=int64_t;
#ifdef NDEBUG
#error Keep assertions enabled
#endif

#include "support.hpp"
struct Job {int id,p,q; I n;};
string check(Job j){
    auto [id,p,q,n]=j;
    auto a=support(p,n),b=support(q,n);
    vector<int> diff(q);
    vector<I> qhist(p+1);
    int fill=0,block=0;
    for(int i=0;i<p;i++){
        fill+=a[i]*b[i];
        block+=b[i];
    }
    for(int i=0;i<q;i++){
        qhist[block]++;
        diff[i]=b[(i+p)%q]-b[i];
        block+=diff[i];
    }
    vector<I> hist(p+1);
    int origin=fill;
    for(I start=0;start<I(p)*q;start+=p){
        int y=start%q;
        for(int i=0;i<p;i++){
            ++hist[fill];
            fill+=a[i]*diff[y];
            if(++y==q) y=0;
        }
    }
    assert(fill==origin);
    ostringstream out;
    for(auto t:{&hist,&qhist}){
        out<<(t==&hist?'A':'Q')<<' '<<id<<' '<<p;
        for(int i=0;i<=p;i++) if((*t)[i]) out<<' '<<i<<':'<<(*t)[i];
        out<<'\n';
    }
    return out.str();
}
int main(){
    vector<Job> jobs;
    Job j;
    while(cin>>j.id>>j.p>>j.q>>j.n) jobs.push_back(j);
    assert(cin.eof() && jobs.size()==144);
    vector<string> lines(jobs.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=int(jobs.size())-1;i>=0;i--) lines[i]=check(jobs[i]);
    for(auto& s:lines) cout<<s;
}
