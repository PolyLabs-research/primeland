// Reuse the two signed integer transforms behind the class averages.
#include <bits/stdc++.h>
#include <omp.h>
namespace previous {
#include "../constant/population.cpp"
}
using namespace std;
using previous::I;
using previous::Wide;
using previous::decimal;
using previous::Kernel;

struct Local {
    int r,m;
    vector<int> log;
    vector<I> diff;
    I peak=0;
    explicit Local(int prime):r(prime),m((r-1)/2) {
        Kernel k(r,true);
        log=move(k.logs);
        for(auto t:k.c) {
            I z=t[0]-t[1];
            diff.push_back(z);
            peak=max(peak,abs(z));
        }
    }
    I at(int a,int b) const {return diff[m+log[a]-log[b]];}
};

static string signed_text(Wide v) {
    return v<0?"-"+decimal(-v):decimal(v);
}

struct Ray {int a,b;};
static vector<Ray> make_rays(int stop) {
    vector<Ray> rays;
    for(int b=1;b<=stop;b++) for(int a=1;a<=b;a++)
        if(gcd(a,b)==1) rays.push_back({a,b});
    return rays;
}

// Weight of all pairs (ka,kb), including the other order when a!=b.
static I weight(int p,int a,int b) {
    I n=(p-1)/b;
    I v=n*p*p-I(p)*(a+b)*(n*(n+1)/2)+I(a)*b*(n*(n+1)*(2*n+1)/6);
    assert(v>0);
    return a==b?v:2*v;
}

static string calculate(const Local& a,const Local& b,const vector<Ray>& rays) {
    int p=a.r;
    assert(p<b.r && p<50000 && b.r<300000);
    I s=I(p)*(p-1)/2;
    assert(Wide(a.peak)*b.peak<=numeric_limits<Wide>::max()/s/s);
    assert(a.peak<=numeric_limits<I>::max()/p);
    Wide whole=0;
    for(int d=1;d<p;d++) {
        auto x=a.diff.data()+a.m-a.log[d];
        auto y=b.diff.data()+b.m-b.log[d];
        Wide row=0;
        for(int e=d+1;e<p;e++)
            row+=Wide((p-e)*x[a.log[e]])*y[b.log[e]];
        whole+=(2*row+Wide(p-d)*a.diff[0]*b.diff[0])*(p-d);
    }
    ostringstream out;
    out<<p<<" "<<b.r<<" "<<signed_text(whole);
    Wide partial=0;
    size_t j=0;
    for(int cut=1;cut<=512;cut*=2) {
        while(j<rays.size() && rays[j].b<=cut && rays[j].b<p) {
            auto [u,v]=rays[j++];
            partial+=Wide(a.at(u,v))*b.at(u,v)*weight(p,u,v);
        }
        if(cut>=p-1) assert(partial==whole);
        out<<" "<<signed_text(partial);
    }
    return out.str();
}

int main() {
    vector<pair<int,int>> pairs;
    map<int,int> id;
    int p,q;
    while(cin>>p>>q) {
        assert(3<=p && p<q && p<50000 && q<300000);
        id.emplace(p,id.size());
        id.emplace(q,id.size());
        pairs.emplace_back(id.at(p),id.at(q));
    }
    vector<int> primes(id.size());
    for(auto [r,i]:id) {
        for(int t=2;t<=r/t;t++) assert(r%t);
        primes[i]=r;
    }
    vector<unique_ptr<Local>> loc(id.size());
    auto rays=make_rays(512);
    vector<string> out(pairs.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)primes.size();i++) loc[i]=make_unique<Local>(primes[i]);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<(int)pairs.size();i++) {
        auto [j,k]=pairs[i];
        out[i]=calculate(*loc[j],*loc[k],rays);
    }
    for(auto &line:out) cout<<line<<'\n';
}
