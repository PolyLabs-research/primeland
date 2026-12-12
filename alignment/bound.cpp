// Post-study check. Which groups can be excluded using only their exact
// sum and the possible one-step changes dictated by q?
#include "verify.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <sstream>

string bound(const Case& c,bool adapted,Counts* result=nullptr){
    int p=c.p,q=c.q;
    Cycles m(c);
    int target=int(sqrt(p)),B=adapted?(q+target-1)/target:32;
    Transform tr(p,m.a);
    Selected remaining;
    I safeLow=0,safeHigh=0,safeBoth=0;
    for(int j=0;j<B;j++){
        int l=j*q/B,r=(j+1)*q/B,w=r-l;
        auto sums=tr.totals(m.b,p,l,r);
        // Relative q count v and cumulative absolute change u.
        vector<int> v(w),u(w);
        for(int i=1;i<w;i++){
            int d=m.delta[l+i-1];
            v[i]=v[i-1]+d;
            u[i]=u[i-1]+abs(d);
        }
        I total=accumulate(v.begin(),v.end(),I(0));
        I distance=accumulate(u.begin(),u.end(),I(0));
        I lo=0,hi=0;
        for(int i=0;i<w;i++){
            if(i) distance+=I(2*i-w)*(u[i]-u[i-1]);
            I drift=I(w)*v[i]-total;
            lo=min(lo,drift-distance);
            hi=max(hi,drift+distance);
            if(c.e==4){
                I actual=0;
                for(int k=0;k<w;k++) actual+=abs(u[i]-u[k]);
                assert(distance==actual);
            }
        }
        for(int t=0;t<p;t++){
            I twice=2LL*sums[I(t)*q%p];
            bool sparse=twice+lo>2LL*w*c.low,dense=twice+hi<2LL*w*c.high;
            if(!sparse) remaining[0].push_back({t,l,r});
            if(!dense) remaining[1].push_back({t,l,r});
            safeLow+=sparse*w;
            safeHigh+=dense*w;
            safeBoth+=(sparse&&dense)*w;
            if(c.e==4) for(int y=l;y<r;y++){
                I start=I(t)*q+y;
                int x=0;
                for(int k=0;k<p;k++) x+=m.a[(start+k)%p]*m.b[(y+k)%q];
                assert(twice+lo<=2LL*w*x && 2LL*w*x<=twice+hi);
            }
        }
    }
    Counts exact=check_runs(c,m,Both,remaining,false);
    if(result) *result=exact;
    ostringstream out;
    out<<c.id<<','<<B<<','<<I(p)*q<<','<<safeLow<<','<<safeHigh<<','<<safeBoth<<','<<exact[0]<<','<<exact[1];
    return out.str();
}

void measure(const Case& c){
    using Clock=chrono::steady_clock;
    for(int round=0;round<3;round++) for(int j=0;j<2;j++){
        bool adaptive=(round+j+c.id)%2;
        auto start=Clock::now();
        Counts hits{};
        if(adaptive) bound(c,true,&hits);
        else hits=full_scan(c,Cycles(c));
        double seconds=chrono::duration<double>(Clock::now()-start).count();
        cout<<c.id<<','<<round<<','<<adaptive<<','<<hits[0]<<','<<hits[1]<<','
            <<fixed<<setprecision(7)<<seconds<<endl;
    }
}

int main(int argc,char** argv){
    bool timing=argc==2 && string(argv[1])=="--time";
    assert(timing||argc==1);
    Case c;
    vector<Case> cases;
    if(timing){
        cout<<"id,round,adaptive,sparse,dense,total_s"<<endl;
        while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high)
            if(c.id%24<3) measure(c);
        return 0;
    }
    cout<<"id,groups,starts,safe_sparse,safe_dense,safe_both,sparse,dense\n";
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high)
        cases.push_back(c);
    vector<string> results(cases.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<int(cases.size());i++)
        results[i]=bound(cases[i],false)+"\n"+bound(cases[i],true);
    for(auto& row:results) cout<<row<<'\n';
}
