// Numerical diagnostic only. Visit choices in decreasing local t, with a looser
// product threshold, and use the unrounded versions of the two error estimates.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
using namespace std;
using I=long long;
struct Local {
    int p,s;
    bool ns;
    double b,r,single,k,v,t,w,extra;
};
vector<Local> options;
double rational(string s){
    size_t j=s.find('/');
    return j==string::npos?stod(s):stod(s.substr(0,j))/stod(s.substr(j+1));
}
void setup(){
    ifstream input("../tightening_local.csv");
    string line;
    getline(input,line);
    map<string,vector<double>> small;
    while(getline(input,line)){
        replace(line.begin(),line.end(),',',' ');
        istringstream row(line);
        string p,name,v,r,x,y,s;
        row>>p>>name>>v>>r>>x>>y>>s;
        small[name]={rational(x),rational(r),rational(s),rational(v)};
    }
    assert(small.size()==230);
    constexpr int top=2300000;
    vector<int> factor(top+1,0);
    for(int j=2;j<=top;j++) if(!factor[j])
        for(int i=j;i<=top;i+=j) factor[i]=j;
    for(int m=3;m<=top;m+=2){
        int p=factor[m],n=m;
        while(n%p==0) n/=p;
        if(n!=1) continue;
        // Sum Euler totients at exponents e-2, e-4, ... above zero.
        int a=2+(p-3)/2*(m/p);
        for(int u=m/p/p;u>=p;u/=p*p) a+=u-u/p;
        for(bool ns:{false,true}){
            if(ns && (m!=p || p==3)) continue;
            double k=(ns?p+3.:p+1.)/p/(m==p?2:1);
            double b=ns?sqrt(24./(p+1)):5/(3*sqrt(2.*a));
            double r=ns?1:sqrt(double(p)/(p-1)/a)*5/3,single=0;
            double v=ns?1:a/2.;
            if(m<600 || m==729){
                auto c=small.at((ns?"N":"S")+to_string(m));
                b=m==3?1:c[0]/pow(m,0.25);
                r=c[1];single=c[2];
                assert(v==c[3]);
            }
            options.push_back({p,m,ns,b,r,single,k,v,b*sqrt(max(k,1.)),log(m),log(p)/(p-1)});
        }
    }
    sort(options.begin(),options.end(),[](auto a,auto b){return a.t>b.t;});
}
struct Prefix {
    I h=1,q=1;
    double b=1,r=1,single=0,k=1,v=1,t=1,w=0,extra=0;
    int active=0;
};
vector<pair<I,I>> needed;
I nodes=0;
void visit(const Prefix& x,int index){
    ++nodes;
    if(x.active){
        double g=x.w+1+x.extra, z=1-1/x.v;
        double linear=sqrt(4.5*z)*g;
        double grid=4*x.w*g*z;
        double integral=acos(-1.)*acos(-1.)/6*x.k*max(1.,x.v-1);
        double gap=max(1-x.r,x.active==1?x.single:0.);
        if(x.h<11 || x.b*(linear+min(grid,integral)/sqrt(x.v))>=gap-1e-10)
            needed.emplace_back(x.h,x.q);
    }
    for(int j=index;j<int(options.size());++j){
        const auto& a=options[j];
        if(a.t*x.t<1./252.1) break;
        if(x.h*a.s>=10000000000LL || x.h%a.p==0) continue;
        visit({x.h*a.s,x.q*(a.ns?a.p:1),x.b*a.b,x.r*a.r,max(a.single,x.single),
               x.k*a.k,x.v*a.v,x.t*a.t,x.w+a.w,x.extra+a.extra,x.active+(a.v>1)},j+1);
    }
}
int main(){
    setup();
    visit(Prefix(),0);
    sort(needed.begin(),needed.end());
    vector<pair<I,I>> saved;
    I h,q;
    while(cin>>h>>q) saved.emplace_back(h,q);
    assert(saved.size()==316563);
    assert(includes(saved.begin(),saved.end(),needed.begin(),needed.end()));
    cerr<<"Numerical audit: "<<nodes<<" nodes, "<<needed.size()<<" needed, all present\n";
}
