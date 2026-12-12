// Independent checks from multiplicative inverses and integer convolutions.
// This code has no dependency on the histogram scan or its mask builder.
#include "../tails/support.hpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
using namespace std;
using I=int64_t;
using Wide=__int128_t;
constexpr int mod=469762049;

static int mul(int a,int b){return I(a)*b%mod;}
static int power(int x,int k){
    int z=1;
    for(;k;k>>=1,x=mul(x,x)) if(k&1) z=mul(z,x);
    return z;
}
static int add(int a,int b){return a+b>=mod?a+b-mod:a+b;}
static int sub(int a,int b){return a<b?a-b+mod:a-b;}

// For an even mask c(-x)=c(x), cyclic correlation equals cyclic convolution.
// Forward transform in bit-reversed output order, then square and invert.
static vector<int> pairs_at_distance(const vector<int>& mask,bool direct){
    int r=mask.size(),n=1;
    while(n<2*r) n*=2;
    assert((mod-1)%n==0 && r<mod);
    int root=power(3,(mod-1)/n);
    assert(power(root,n/2)==mod-1 && power(root,n)==1);
    vector<int> z(n),roots(n);
    copy(mask.begin(),mask.end(),z.begin());
    for(int i=1;i<r;i++) assert(mask[i]==mask[r-i]);
    for(int m=n/2;m;m/=2){
        int step=power(root,n/(2*m));
        roots[m]=1;
        for(int j=1;j<m;j++) roots[m+j]=mul(roots[m+j-1],step);
        for(int k=0;k<n;k+=2*m) for(int j=0;j<m;j++){
            int u=z[k+j],v=z[k+j+m];
            z[k+j]=add(u,v);
            z[k+j+m]=mul(sub(u,v),roots[m+j]);
        }
    }
    int inv=power(n,mod-2);
    for(int& x:z) x=mul(mul(x,x),inv);
    for(int m=1;m<n;m*=2){
        // Reverse the powers within a stage and flip signs for inverse roots.
        reverse(roots.begin()+m+1,roots.begin()+2*m);
        for(int j=1;j<m;j++) roots[m+j]=mod-roots[m+j];
        for(int k=0;k<n;k+=2*m) for(int j=0;j<m;j++){
            int u=z[k+j],v=mul(z[k+j+m],roots[m+j]);
            z[k+j]=add(u,v);
            z[k+j+m]=sub(u,v);
        }
    }
    int live=accumulate(mask.begin(),mask.end(),0);
    for(int i=0;i<r;i++){
        z[i]=add(z[i],z[i+r]);
        assert(z[i]<=live);
        if(direct){
            int count=0;
            for(int j=0;j<r;j++) count+=mask[j]*mask[(j+i)%r];
            assert(z[i]==count);
        }
    }
    z.resize(r);
    assert(z[0]==live && accumulate(z.begin(),z.end(),I(0))==I(live)*live);
    return z;
}

static string decimal(Wide value){
    assert(value>=0);
    string s;
    do {s.push_back('0'+int(value%10));value/=10;} while(value);
    reverse(s.begin(),s.end());
    return s;
}

struct Results {
    I a,b;
    Wide first,second,long_square;
    int centre;
};

static Results evaluate(int p,int q,I product,bool direct){
    auto a=support(p,product);
    auto b=support(q,product);
    auto u=pairs_at_distance(a,direct);
    auto v=pairs_at_distance(b,direct);
    Wide second=Wide(p)*u[0]*v[0];
    for(int d=1;d<p;d++) second+=Wide(2)*(p-d)*u[d]*v[d];
    I current=accumulate(b.begin(),b.begin()+p,I(0)),sum=0;
    Wide long_square=0;
    for(int j=0;j<q;j++){
        sum+=current;
        long_square+=Wide(current)*current;
        current+=b[(j+p)%q]-b[j];
    }
    assert(sum==I(p)*v[0]);
    Wide cross=Wide(p)*v[0];
    for(int d=1;d<p;d++) cross+=Wide(2)*(p-d)*v[d];
    assert(cross==long_square);
    int centre=0;
    for(int j=-p/2;j<=p/2;j++) centre+=a[(p+j)%p]*b[(q+j)%q];
    return {u[0],v[0],Wide(p)*u[0]*v[0],second,long_square,centre};
}

static long peak(){
    ifstream f("/proc/self/status");
    string key;
    long x;
    while(f>>key){
        if(key=="VmHWM:" && f>>x) return x;
        getline(f,key);
    }
    return -1;
}

int main(int argc,char** argv){
    bool direct=argc==2 && string(argv[1])=="--direct";
    for(int i=2;i<=mod/i;i++) assert(mod%i);
    int p,q; I n;
    while(cin>>p>>q>>n){
        assert(p>=3 && q>p && q<=(1<<25) && n>0 && n<I(p)*q);
        auto t=chrono::steady_clock::now();
        auto stats=evaluate(p,q,n,direct);
        double seconds=chrono::duration<double>(chrono::steady_clock::now()-t).count();
        cout<<stats.a<<' '<<stats.b<<' '<<decimal(stats.first)<<' '
            <<decimal(stats.second)<<' '<<decimal(stats.long_square)<<' '
            <<stats.centre<<' '<<fixed<<setprecision(9)<<seconds<<' '<<peak()<<'\n';
    }
}
