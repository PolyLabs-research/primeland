#include "common.hpp"

// Same scores and inequalities as alignment/bound.cpp. Parallelise by group
// index. Use 64-bit group boundaries as j*q can now exceed INT_MAX.
Answer means(const Case& c){
    int p=c.p,q=c.q,target=int(sqrt(p)),groups=(q+target-1)/target;
    Cycles m(c);
    Transform tr(p,m.a);
    I clear=0,sparse=0,dense=0,total=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:clear,sparse,dense,total)
    for(int j=0;j<groups;j++){
        int l=I(j)*q/groups,r=I(j+1)*q/groups,w=r-l;
        auto sums=tr.totals(m.b,p,l,r);
        vector<int> v(w),u(w);
        for(int i=1;i<w;i++){
            int step=m.delta[l+i-1];
            v[i]=v[i-1]+step;
            u[i]=u[i-1]+abs(step);
        }
        I driftSum=accumulate(v.begin(),v.end(),I(0));
        I distance=accumulate(u.begin(),u.end(),I(0));
        I lo=0,hi=0;
        for(int i=0;i<w;i++){
            if(i) distance+=I(2*i-w)*(u[i]-u[i-1]);
            I drift=I(w)*v[i]-driftSum;
            lo=min(lo,drift-distance);
            hi=max(hi,drift+distance);
        }
        // d=tq mod p visits every phase once, in some order.
        for(int d=0;d<p;d++){
            I sum=sums[d];
            total+=sum;
            if(2*sum+lo>2LL*w*c.low && 2*sum+hi<2LL*w*c.high){
                clear+=w;
                continue;
            }
            // Recover X(l) from the sum and changes internal to the group.
            I base=sum;
            for(int y=l;y<r-1;y++) base-=I(r-1-y)*m.a[d+y]*m.delta[y];
            assert(base%w==0 && base>=0 && base<=I(w)*p);
            int x=base/w;
            for(int y=l;y<r;y++){
                sparse+=x<=c.low;
                dense+=x>=c.high;
                x+=m.a[d+y]*m.delta[y];
            }
        }
    }
    assert(total==I(p)*accumulate(m.a.begin(),m.a.begin()+p,0)*accumulate(m.b.begin(),m.b.end(),0));
    return {clear,sparse,dense};
}
int main(){ run_panel("mean",means); }
