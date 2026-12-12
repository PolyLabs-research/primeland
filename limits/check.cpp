#include "wide.hpp"

static void coverage(){
    for(int p:{3,255,256,257,8193,923227,2500009,4194301})
      for(int n:{1,5,8,16}) for(int w:{1,257,3072,6144,16384,65536,131072}){
        if(w==1 && p>8193) continue;
        Queue queue;
        int start=0,last=w,l,r;
        while(queue.claim(p,n,w,true,l,r)){
            int expected=min({p-start,w,max(256,((p-start)/(2*n))/128*128)});
            assert(l==start && r-l==expected && r-l<=last && r>l);
            start=r;
            last=r-l;
        }
        assert(start==p);
      }
}

int main(){
    coverage();
    Case c;int count=0;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        auto ref=histogram<0>(c);
        for(int n:{1,5}){
            omp_set_num_threads(n);
            for(int width:{128,1024,3072,4096,6144,8192,16384,65536,131072}){
                Summary s;
                assert(wide(c,width,s)==ref);
                assert(s.team==n && s.full_phases==width*s.full);
                assert(s.widest==min({c.p,width,max(256,c.p/(2*n*128)*128)}));
            }
        }
        count++;
    }
    cout<<count<<" direct grids, nine requests and two pool sizes passed\n";
}
