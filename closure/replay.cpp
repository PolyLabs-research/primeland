// Independent witness check using ordered pairs and positions of markers.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
struct Row {int h,q,retry,l,m;};
int power(int b,int e,int mod){
    long long v=1;
    while(e){
        if(e%2) v=v*b%mod;
        b=1LL*b*b%mod;
        e/=2;
    }
    return v;
}
struct Window {U keep,flag;};
struct Table {
    int size,step,start=0;
    vector<Window> cells;
    Table(int p,int s,bool ns,int retry):size(s),step(64%s),cells(s){
        int n=1;
        if(ns){
            assert(s==p && p!=3);
            while(power(n,(p-1)/2,p)!=p-1) ++n;
        }
        if(retry) n=4*n%s;
        vector<int> count(s);
        for(int a=1;a<s;a++) if(a%p){
            int b=1LL*n*power(a,s-s/p-1,s)%s;
            assert(1LL*a*b%s==n);
            ++count[((a+b)*(1LL+s)/2)%s];
        }
        Window w{0,0};
        for(int i=s+62;i>=0;--i){
            int c=count[i%s];
            w.keep=(w.keep<<1)|(c>0);
            w.flag=(w.flag<<1)|(ns?c>0:c%2);
            if(i<s) cells[i]=w;
        }
    }
};
void verify(Row r){
    assert(r.h>1 && r.h<1000000000 && r.h%2 && r.q>0 && r.h%r.q==0);
    assert(r.retry==0 || r.retry==1);
    vector<Table> tables;
    int left=r.h;
    for(int i=3;left>1;i+=2){
        int p=i*i>left?left:i;
        if(left%p) continue;
        int s=1;
        do {s*=p;left/=p;} while(left%p==0);
        tables.emplace_back(p,s,r.q%p==0,r.retry);
    }
    vector<int> at;
    at.reserve(r.m);
    int total=0;
    for(int x=0;x<r.h;x+=64){
        U keep=r.h-x>=64?~U(0):(U(1)<<(r.h-x))-1,flags=keep;
        for(auto& t:tables){
            Window w=t.cells[t.start];
            keep&=w.keep;
            flags&=w.flag;
            t.start+=t.step;
            if(t.start>=t.size) t.start-=t.size;
        }
        while(flags){
            U below=(flags&-flags)-1;
            at.push_back(total+__builtin_popcountll(keep&below));
            flags&=flags-1;
        }
        total+=__builtin_popcountll(keep);
    }
    assert(total==r.l && int(at.size())==r.m && r.m>0 && r.m<total);
    // A repeat with c copies must carry each marker to the one M/c places on.
    for(int c=2;c<=r.m;c++) if(r.m%c==0 && total%c==0){
        int j=0,d=r.m/c;
        while(j+d<r.m && at[j+d]-at[j]==total/c) ++j;
        assert(j+d<r.m);
    }
}
int main(){
#ifdef NDEBUG
#error Assertions are required
#endif
    Row r;
    vector<Row> rows;
    while(cin>>r.h>>r.q>>r.retry>>r.l>>r.m) rows.push_back(r);
    assert(cin.eof() && rows.size()==316563);
    #pragma omp parallel for schedule(dynamic,4)
    for(int j=int(rows.size())-1;j>=0;j--) verify(rows[j]);
    cerr<<"Replayed "<<rows.size()<<" full periods via ordered pairs\n";
}
