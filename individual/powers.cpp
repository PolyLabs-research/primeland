// Standalone exhaustive check. Count ordered unit pairs and use a prefix function.
// The period is measured over the original modulus, including constant lists.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <sstream>
#include <vector>
using namespace std;
int period(const vector<int>& w,vector<int>& prefix){
    int n=w.size();
    prefix[0]=0;
    for(int i=1;i<n;i++){
        int j=prefix[i-1];
        while(j && w[i]!=w[j]) j=prefix[j-1];
        prefix[i]=j+(w[i]==w[j]);
    }
    int d=n-prefix[n-1];
    return n%d?n:d;
}
string audit(int p,int h){
    vector<int> inv(h), mass(h),w,prefix(h);
    for(int a=1;a<h;a++) if(a%p){
        for(int i=1;i<h;i++) if(a*i%h==1){ inv[a]=i;break; }
        assert(inv[a]);
    }
    ostringstream out;
    int flat=0,full=0,early=0;
    for(int n=1;n<h;n++) if(n%p){
        fill(mass.begin(),mass.end(),0);
        for(int a=1;a<h;a++) if(inv[a]){
            int s=a+n*inv[a]%h;
            mass[((s&1)?s+h:s)/2%h]++;
        }
        w.clear();
        for(int v:mass) if(v) w.push_back(v);
        int d=period(w,prefix);
        if(d==1) flat++;
        else if(d==int(w.size())) full++;
        else {
            ++early;
            out<<"E "<<h<<' '<<n<<' '<<w.size()<<' '<<d<<'\n';
        }
    }
    out<<"S "<<h<<' '<<flat<<' '<<full<<' '<<early<<'\n';
    return out.str();
}
int main(){
#ifdef NDEBUG
#error Keep assertions enabled
#endif
    vector<pair<int,int>> jobs;
    for(int p=3;p<=1000;p+=2){
        bool prime=true;
        for(int j=3;j*j<=p;j+=2) if(p%j==0) prime=false;
        if(prime) for(int h=p;h<=10000;h*=p) jobs.emplace_back(p,h);
    }
    vector<string> output(jobs.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<int(jobs.size());++i) output[i]=audit(jobs[i].first,jobs[i].second);
    for(auto& s:output) cout<<s;
}
