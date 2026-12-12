// Brute force all affine permutations. Generate survivors from ordered pairs.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using I=long long;

bool prime(int x){
    for(int d=2;d*d<=x;d++) if(x%d==0) return false;
    return x>=2;
}

int main(int argc,char**){
    bool extra=argc>1;
    cout<<"p,q,width,products,permutations_per_pair,self_tests,self_hits,unexpected_self,other_tests,other_hits\n";
    for(int p=3;p*p<250;p+=2) if(prime(p))
    for(int q=p+2;p*q<=250;q+=2) if(prime(q)){
        int h=p*q;
        if(extra && h>100) continue;
        vector<int> units;
        for(int i=1;i<h;i++) if(gcd(i,h)==1) units.push_back(i);
        vector<vector<int>> raw(h,vector<int>(h)),x=raw;
        for(int l:units) for(int r:units) raw[l*r%h][(l+r)*((h+1)/2)%h]=1;
        for(int w=1;w<=(extra?h-1:p);w++){
            for(int n:units) for(int i=0;i<h;i++) x[n][i]+=raw[n][(i+w-1)%h];
            I own=0,other=0,bad=0,pairs=0;
            auto test=[&](int n,int m){
                ++pairs;
                for(int u:units) for(int v=0;v<h;v++){
                    bool same=true;
                    for(int i=0,j=v;i<h;i++,j=(j+u)%h) if(x[n][i]!=x[m][j]){
                        same=false;
                        break;
                    }
                    if(!same) continue;
                    if(n!=m){
                        ++other;
                        assert((w==1 || w==h-1) && u*u*n%h==m && v==(w==1?0:(1+h-u)%h));
                        continue;
                    }
                    ++own;
                    bool expected=(w==1 || w==h-1) ?
                        u*u%h==1 && v==(w==1?0:(1+h-u)%h) :
                        (u==1 && v==0) || (u==h-1 && v==h+1-w);
                    if(!expected) ++bad;
                }
            };
            for(int n:units){
                test(n,n);
                if(extra || (h<=100 && w==p)) for(int m:units) if(m!=n) test(n,m);
            }
            I c=units.size(),k=h*c;
            cout<<p<<','<<q<<','<<w<<','<<c<<','<<k<<','<<k*c<<','<<own<<','
                <<bad<<','<<k*(pairs-c)<<','<<other<<'\n';
        }
    }
}
