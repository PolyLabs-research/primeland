#include "common.hpp"

// The earlier scalar recurrence with one starting dot product per thread.
Answer scalar(const Case& c){
    Cycles m(c);
    I sparse=0,dense=0;
    #pragma omp parallel reduction(+:sparse,dense)
    {
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        int l=I(k)*c.p/n,r=I(k+1)*c.p/n;
        auto start=[&](int t){
            int d=I(t)*c.q%c.p;
            return inner_product(m.b.begin(),m.b.begin()+c.p,m.a.begin()+d,0);
        };
        int x=start(l);
        for(int t=l;t<r;t++){
            int d=I(t)*c.q%c.p;
            for(int y=0;y<c.q;y++){
                sparse+=x<=c.low;
                dense+=x>=c.high;
                x+=m.a[d+y]*m.delta[y];
            }
        }
        assert(x==start(r));
    }
    return {0,sparse,dense};
}
int main(){ run_panel("scalar",scalar); }
