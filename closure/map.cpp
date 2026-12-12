// Exhaustive branch and bound for the remaining choices. All bounds round outwards.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Z=uint64_t;
using Wide=__uint128_t;
constexpr Z D=100000000, LIMIT=9999999999ULL, CUT=252, CAP=36*CUT*CUT;
constexpr Z ceildiv(Z a,Z b){return a/b+(a%b!=0);}
constexpr Z mul(Z a,Z b){return ceildiv(a*b,D);}
Z up_sqrt(Wide x){
    Z y=sqrt(double(x));
    while(Wide(y)*y<x) ++y;
    while(y && Wide(y-1)*(y-1)>=x) --y;
    return y;
}
Z log_upper(Z n){
    // log(2) < 0.694. Round the binary mantissa upwards in 1/32 steps.
    int i=63-__builtin_clzll(n);
    Z base=Z(1)<<i;
    Z j=ceildiv(32*(n-base),base);
    // log(1+x) <= x-x^2/2+x^3/3 for x >= 0
    return i*69400000ULL + ceildiv(D*(6*32*32*j-3*32*j*j+2*j*j*j),6*32*32*32);
}
struct Entry {
    Z p,m,ns,b,rho,single,k,t,a,markers,extra;
};
struct State {
    Z h=1,q=1,l=1,markers=1,b=D,rho=D,single=0,k=D,t=D,extra=0,active=0;
};
struct Stats {
    Z visits=0, direct=0, volume=0, maximum=0;
};
vector<vector<Entry>> choices;
void generate(){
    struct Small{Z b=0,r=0,s=0;};
    Small small[730][2]={};
    ifstream f("coefficients.txt");
    int label; Z b,r,s,rows=0;
    while(f>>label>>b>>r>>s) {
        assert(abs(label)<=729 && label && !small[abs(label)][label<0].b);
        small[abs(label)][label<0]={b,r,s}; ++rows;
    }
    assert(rows==229);
    vector<bool> prime(CAP+1,true);
    for(Z p=3;p<=CAP;p+=2) if(prime[p]){
        for(Z i=2*p;i<=CAP;i+=p) prime[i]=false;
        auto& group=choices.emplace_back();
        for(Z m=p;m<=CAP;m*=p) {
            Z a=2+(p-3)/2*(m/p);
            for(Z j=m/p/p;j>1;j=j/p/p) a+=(j/p)*(p-1);
            for(Z ns=0;ns<=1;ns++){
                if(ns && (m!=p || p==3)) continue;
                Z k=ns ? ceildiv(D*(p+3),2*p) : ceildiv(D*(p+1),p*(p==m?2:1));
                Small c;
                if(m<600 || m==729) {
                    c=small[m][ns]; assert(c.b);
                } else if(ns){
                    c={up_sqrt(ceildiv(24*D*D,p+1)),D,0};
                } else {
                    // d >= 3/5. Bound rho by Parseval using the actual A.
                    c={up_sqrt(ceildiv(25*D*D,18*a)),
                       up_sqrt((Wide(25)*D*D*p+9*(p-1)*a-1)/(9*(p-1)*a)),0};
                }
                Z t= k<=D ? c.b : up_sqrt((Wide(c.b)*c.b*k+D-1)/D);
                assert(c.b<=D && t<=D && t*t<=36*D*D/m);
                if(!ns && a>2) {
                    assert(c.r<=70*D/100 && max(D-c.r,c.s)>=D/2);
                } else assert(c.r==D);
                group.push_back({p,m,ns,c.b,c.r,c.s,k,t,ns?(p-1)/2:a,ns?(p-1)/2:2,
                                 ceildiv(log_upper(p),p-1)});
            }
        }
    }
}
bool needs_scan(const State& x) {
    // G and W in units of D. Compute normalized coefficients in units of 10^4.
    Z w=log_upper(x.h),g=w+D+x.extra;
    Z gap=max(D-x.rho,x.active==1?x.single:0);
    assert(gap>=D/2 && x.k<=10*D && w<24*D && g<30*D);
    Z a=ceildiv(100000000ULL*(x.l-x.markers),x.l); // 1-1/v
    Z root=up_sqrt(a);
    Z j=ceildiv(2122*g*root,1000*D);
    // For R take the smaller of the grid and integral estimates.
    Z inv=up_sqrt(ceildiv(D*x.markers,x.l)); // 10000/sqrt(v)
    Z w4=ceildiv(w,10000),g4=ceildiv(g,10000);
    Z r1=ceildiv(4*w4*g4*inv,D);
    // Dropping the factor 1-1/v in r1 is conservative.
    Z over=up_sqrt(ceildiv(D*x.l,x.markers));
    // max(1,v-1)/sqrt(v) = max(1/sqrt(v),sqrt(v)-1/sqrt(v)).
    Z r2=Z((Wide(1645)*x.k*max(inv,over-(inv-1))+1000*D-1)/(1000*D));
    return x.b*(j+min(r1,r2))>=gap*10000;
}
void extend(State x,int start,Stats& stats,vector<pair<Z,Z>>& out){
    assert(x.k<=10*D && x.markers<=x.l && x.l<=x.h && x.h<=LIMIT);
    stats.visits++;
    if(x.active && (x.h<11 || needs_scan(x))){
        out.emplace_back(x.h,x.q);
        stats.direct++; stats.volume+=x.h; stats.maximum=max(stats.maximum,x.h);
    }
    Z cap=min(LIMIT/x.h,Z(Wide(CAP)*x.t*x.t/(D*D)));
    for(int i=start;i<int(choices.size()) && choices[i][0].p<=cap;i++) {
        for(const Entry& e:choices[i]){
            if(e.m>cap) continue;
            Z t=mul(x.t,e.t);
            if(t*CUT<D) continue;
            State y=x;
            y.t=t; y.h*=e.m; y.q*=e.ns?e.p:1;
            y.l*=e.a; y.markers*=e.markers;
            y.b=mul(x.b,e.b); y.rho=mul(x.rho,e.rho); y.k=mul(x.k,e.k);
            y.extra+=e.extra;
            if(!e.ns && e.a>2) {++y.active;y.single=e.single;}
            extend(y,i+1,stats,out);
        }
    }
}
int main(){
#ifdef NDEBUG
#error Assertions are required
#endif
    generate();
    Stats stats;
    vector<pair<Z,Z>> out;
    extend(State(),0,stats,out);
    assert(stats.maximum<1000000000 && stats.direct==316563);
    sort(out.begin(),out.end());
    assert(adjacent_find(out.begin(),out.end())==out.end());
    for(auto [h,q]:out) cout<<h<<' '<<q<<'\n';
    cerr<<"Visited "<<stats.visits<<" retained "<<stats.direct<<" volume "<<stats.volume<<" max "<<stats.maximum<<'\n';
}
