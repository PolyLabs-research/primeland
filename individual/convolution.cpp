// Exact, ordinary convolution of quadratic characters for all eligible primes.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
constexpr int mod=998244353;
int power(long long a,int n){
    long long y=1;
    while(n){
        if(n&1) y=y*a%mod;
        a=a*a%mod;
        n>>=1;
    }
    return int(y);
}
void transform(vector<int>& a,bool inverse){
    const int n=a.size();
    for(int i=1,j=0;i<n;i++){
        int b=n/2;
        while(j&b){j^=b;b/=2;}
        j^=b;
        if(i<j) swap(a[i],a[j]);
    }
    for(int m=2;m<=n;m*=2){
        int root=power(3,(mod-1)/m);
        if(inverse) root=power(root,mod-2);
        for(int i=0;i<n;i+=m){
            long long w=1;
            for(int j=i;j<i+m/2;j++){
                int u=a[j],v=w*a[j+m/2]%mod;
                a[j]=u+v>=mod?u+v-mod:u+v;
                a[j+m/2]=u<v?u-v+mod:u-v;
                w=w*root%mod;
            }
        }
    }
    if(inverse){
        long long inv=power(n,mod-2);
        for(auto& v:a) v=inv*v%mod;
    }
}
vector<int> scan(int p){
    int n=1;
    while(n<2*p) n*=2;
    vector<int> a(n);
    fill(a.begin()+1,a.begin()+p,mod-1);
    for(long long x=1;x<=p/2;++x) a[x*x%p]=1;
    transform(a,false);
    for(int& x:a) x=1LL*x*x%mod;
    transform(a,true);
    vector<int> good;
    for(int u=1;u<=p/2;u++){
        int c=a[2*u];
        if(c>mod/2) c-=mod;
        assert(abs(c)<2*u && (2*u-1-c)%4==0);
        if(c==2*u-(p-1)/2) good.push_back(u);
    }
    return good;
}
int main(){
#ifdef NDEBUG
#error Keep assertions enabled
#endif
    for(int d=2;d*d<=mod;d++) assert(mod%d);
    for(int f:{2,7,17}) assert(power(3,(mod-1)/f)!=1);
    vector<int> primes;
    for(int p=11;p<=100000;p+=8){
        bool prime=true;
        for(int i=3;i*i<=p;i+=2) if(p%i==0){prime=false;break;}
        if(prime) primes.push_back(p);
    }
    vector<vector<int>> roots(primes.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=int(primes.size())-1;i>=0;i--) roots[i]=scan(primes[i]);
    for(size_t i=0;i<primes.size();i++){
        cout<<primes[i];
        for(int u:roots[i]) cout<<' '<<u;
        cout<<'\n';
    }
}
