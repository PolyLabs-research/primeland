// Independent verification by local ordered pairs and two sorted CRT summands.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Z=int64_t;
using Counts=array<Z,3>;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
struct Part {
    vector<Z> points[2];
    vector<int> mass;
    Part(int p,int other,Z n):mass(p) {
        vector<int> inv(p);
        inv[1]=1;
        for(int a=2;a<p;a++) inv[a]=p-Z(p/a)*inv[p%a]%p;
        for(int a=1;a<p;a++){
            Z b=(n%p)*inv[a]%p;
            assert(a*b%p==n%p);
            mass[(a+b)*((p+1)/2)%p]++;
        }
        // The multiples of other project in sorted order.
        for(int i=0;i<p;i++){
            Z t=Z(i)*other;
            int w=mass[t%p];
            assert(w>=0 && w<=2);
            if(w) points[w-1].push_back(t);
        }
    }
};
Z less_than(const vector<Z>& a,const vector<Z>& b,Z z){
    Z total=0;
    size_t j=b.size();
    for(Z x:a){
        while(j && x+b[j-1]>=z) --j;
        if(!j) break;
        total+=j;
    }
    return total;
}
Z size(Counts a){return a[0]+a[1]+a[2];}
struct Auditor {
    int p,q;
    Z h,n;
    Part a,b;
    Z split[2][2];
    Auditor(int p,int q,Z n):p(p),q(q),h(Z(p)*q),n(n),a(p,q,n),b(q,p,n){
        for(int i:{0,1}) for(int j:{0,1}) split[i][j]=less_than(a.points[i],b.points[j],h);
    }
    Counts prefix(Z x)const{
        Counts c{};
        for(int i:{0,1}) for(int j:{0,1}){
            auto& u=a.points[i]; auto& v=b.points[j];
            c[i+j]+=less_than(u,v,x%h)+less_than(u,v,x%h+h)-split[i][j]
                    +(x/h)*Z(u.size())*Z(v.size());
        }
        return c;
    }
    int w(Z x)const{return a.mass[x%p]*b.mass[x%q];}
};

int main(){
    int p,q,id=0;
    Z n,k,t,length,start,span;
    string mode;
    Counts expected;
    Auditor* check=nullptr;
    while(cin>>p>>q>>n>>mode>>t>>k>>length>>start>>span>>expected[0]>>expected[1]>>expected[2]){
        if(!check || check->p!=p || check->q!=q || check->n!=n){
            delete check;
            check=new Auditor(p,q,n);
            assert(size(check->prefix(check->h))==length);
        }
        ++id;
        if(!k){assert(start==-1 && span==0 && size(expected)==0);continue;}
        auto lo=check->prefix(start),hi=check->prefix(start+span);
        if(mode=="rank"){
            assert(check->w(start) && check->w(start+span-1));
            assert(size(lo)==t%length && size(hi)-size(lo)==k);
        }else assert(start==t%check->h && span==k);
        for(int j:{0,1,2}) assert(hi[j]-lo[j]==expected[j]);
    }
    delete check;
    assert(cin.eof() && id>0);
    cout<<id<<" windows verified by ordered pairs and sorted sums\n";
}
