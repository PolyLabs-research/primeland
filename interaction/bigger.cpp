// Evaluate five preselected budgets and, where requested, the exact interaction.
#include <bits/stdc++.h>
#include <omp.h>
namespace prior {
#include "pair.cpp"
}
using namespace std;
using prior::Local;
using prior::I;
using prior::Wide;
using prior::weight;

struct Sum {
    static constexpr I radix=I(1)<<40;
    Wide hi=0,lo=0;
    void add(Wide product,I times) {
        hi+=(product/radix)*times;
        lo+=(product%radix)*times;
    }
    string show() const {
        return prior::signed_text(hi+lo/radix)+" "+prior::signed_text(lo%radix);
    }
};

static Sum exact(const Local& a,const Local& b) {
    int p=a.r;
    assert(p<230000 && b.r<1250000);
    assert(a.peak<=numeric_limits<I>::max()/p);
    Sum total;
    for(int d=1;d<p;d++){
        auto x=a.diff.data()+a.m-a.log[d];
        auto y=b.diff.data()+b.m-b.log[d];
        Wide row=0;
        for(int e=d+1;e<p;e++)
            row+=Wide(x[a.log[e]]*(p-e))*y[b.log[e]];
        total.add(row,2*(p-d));
        total.add(Wide(a.diff[0])*b.diff[0],I(p-d)*(p-d));
    }
    return total;
}

struct Job {
    int p,q,full;
    array<int,5> cuts;
    string run() const {
        for(int r:{p,q}) for(int d=2;d<=r/d;d++) assert(r%d);
        assert(3<=p && p<q && p<=1000000 && q<=2400000);
        Local a(p),b(q);
        ostringstream out;
        out<<p<<" "<<q<<" ";
        if(full) out<<exact(a,b).show();
        else out<<"0 0";
        int end=*max_element(cuts.begin(),cuts.end());
        assert(end<p && end<=30000);
        map<int,Sum> saved;
        vector<vector<int>> factors(end+1);
        for(int i=2;i<=end;i++) if(factors[i].empty())
            for(int k=i;k<=end;k+=i) factors[k].push_back(i);
        vector<int> skip(end+1);
        Sum part;
        for(int v=1;v<=end;v++){
            for(int r:factors[v]) for(int u=r;u<v;u+=r) skip[u]=v;
            for(int u=1;u<=(v==1?1:v-1);u++) if(skip[u]!=v)
                part.add(Wide(a.at(u,v))*b.at(u,v),weight(p,u,v));
            if(find(cuts.begin(),cuts.end(),v)!=cuts.end()) saved[v]=part;
        }
        for(int c:cuts) out<<" "<<saved.at(c).show();
        return out.str();
    }
};

int main(){
    vector<Job> jobs;
    Job j;
    while(cin>>j.p>>j.q>>j.full) {
        for(int &c:j.cuts) {cin>>c;assert(cin);}
        jobs.push_back(j);
    }
    vector<string> results(jobs.size());
    #pragma omp parallel for schedule(dynamic)
    for(int k=int(jobs.size())-1;k>=0;k--) results[k]=jobs[k].run();
    for(auto &s:results) cout<<s<<'\n';
    return 0;
}
