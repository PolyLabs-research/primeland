// Exact cyclic cross-correlations. One transform of the first mask per grid.
#pragma once
#include "../speed/period.hpp"
#include <string>

struct Case {
    int id,e,p,q;
    string kind;
    I n;
    int low,high;
    I budget() const { return I(p)*(q/100); }
};
struct Cycles {
    vector<int> a,b,delta;
    Cycles(const Case& c):a(c.p+c.q),b(c.q),delta(c.q){
        Local u(c.p,c.n),v(c.q,c.n);
        for(int i=0;i<c.p+c.q;i++) a[i]=u.w[i%c.p]!=0;
        for(int y=0;y<c.q;y++) b[y]=v.w[y]!=0;
        for(int y=0;y<c.q;y++) delta[y]=b[(y+c.p)%c.q]-b[y];
    }
};

class Transform {
    static constexpr int mod=998244353;
    int n=1;
    vector<int> roots,back,mask;
    static int mul(int x,int y){ return I(x)*y%mod; }
    static int power(int x,int k){
        int z=1;
        for(;k;k>>=1,x=mul(x,x)) if(k&1) z=mul(z,x);
        return z;
    }
    static int add(int x,int y){ return x+y>=mod?x+y-mod:x+y; }
    static int sub(int x,int y){ return x>=y?x-y:x-y+mod; }
    // Forward output and inverse input both use bit-reversed order.
    void forward(vector<int>& z) const {
        for(int m=n/2;m;m/=2) for(int k=0;k<n;k+=2*m)
            for(int j=0;j<m;j++){
                int u=z[k+j],v=z[k+j+m];
                z[k+j]=add(u,v);
                z[k+j+m]=mul(sub(u,v),roots[m+j]);
            }
    }
public:
    Transform(int p,const vector<int>& a){
        while(n<2*p) n*=2;
        assert((mod-1)%n==0);
        roots.resize(n); back.resize(n);
        for(int m=1;m<n;m*=2){
            int r=power(3,(mod-1)/(2*m)),s=power(r,mod-2);
            roots[m]=back[m]=1;
            for(int j=1;j<m;j++){
                roots[m+j]=mul(roots[m+j-1],r);
                back[m+j]=mul(back[m+j-1],s);
            }
        }
        mask.resize(n);
        copy_n(a.begin(),p,mask.begin());
        forward(mask);
        int inv=power(n,mod-2);
        for(auto& x:mask) x=mul(x,inv);
    }
    vector<int> totals(const vector<int>& b,int p,int l,int r) const {
        assert(I(r-l)*((p+1)/2)<mod);
        vector<int> z(n);
        // Count how many starts in [l,r) use j, then fold and reverse.
        for(int j=l;j<r+p-1;j++) if(b[j%b.size()])
            z[(p-j%p)%p]+=min(r,j+1)-max(l,j-p+1);
        forward(z);
        for(int i=0;i<n;i++) z[i]=mul(z[i],mask[i]);
        for(int m=1;m<n;m*=2) for(int k=0;k<n;k+=2*m)
            for(int j=0;j<m;j++){
                int u=z[k+j],v=mul(z[k+j+m],back[m+j]);
                z[k+j]=add(u,v);
                z[k+j+m]=sub(u,v);
            }
        for(int i=0;i<p;i++) z[i]=add(z[i],z[i+p]);
        return z;
    }
};

enum Rule { Longer, Eight, Both, Shift, Centre, Full };
inline int blocks(Rule method){ return method==Eight?8:32; }
vector<int> scores(const Case& c,const Cycles& masks,Rule method){
    int p=c.p,q=c.q;
    if(method==Longer){
        vector<int> v(q);
        int count=accumulate(masks.b.begin(),masks.b.begin()+p,0);
        for(int y=0;y<q;y++){ v[y]=count; count+=masks.delta[y]; }
        return v;
    }
    int B=blocks(method);
    Transform tr(p,masks.a);
    vector<int> sums(p*B);
    for(int j=0;j<B;j++){
        int l=j*q/B,r=(j+1)*q/B;
        if(method==Centre){ l=(l+r-1)/2; r=l+1; }
        auto z=tr.totals(masks.b,p,l,r);
        for(int t=0;t<p;t++)
            sums[t*B+j]=z[(I(t)*q+(method==Shift?p/2:0))%p];
    }
    return sums;
}

// Each interval is wholly within one row. The longer-cycle rule uses
// a single template row, replayed for every starting phase of p.
struct Run { int t,l,r; };
using Selected=array<vector<Run>,2>;
Selected select_runs(const Case& c,Rule method,const vector<int>& sums){
    int B=blocks(method),base=c.q/B;
    vector<I> key(sums.size());
    for(int i=0;i<int(sums.size());i++){
        int j=i%B,w=(j+1)*c.q/B-j*c.q/B;
        // Common denominator base*(base+1) for both possible widths.
        key[i]=I(sums[i])*((method==Longer||method==Centre)?1:2*base+1-w);
    }
    vector<int> index(sums.size());
    iota(index.begin(),index.end(),0);
    Selected out;
    for(int side:{0,1}){
        auto cmp=[&](int i,int j){
            if(key[i]==key[j]) return i<j;
            return side?key[i]>key[j]:key[i]<key[j];
        };
        int take=method==Longer?c.q/100:min<I>(index.size(),1+c.budget()/base);
        nth_element(index.begin(),index.begin()+take,index.end(),cmp);
        auto& runs=out[side];
        if(method==Longer){
            sort(index.begin(),index.begin()+take);
            for(int k=0;k<take;k++){
                int y=index[k];
                if(!runs.empty() && runs.back().r==y) runs.back().r++;
                else runs.push_back({0,y,y+1});
            }
        }else{
            sort(index.begin(),index.begin()+take,cmp);
            I left=c.budget();
            for(int k=0;k<take&&left;k++){
                int i=index[k],j=i%B,l=j*c.q/B;
                int w=min<I>(left,(j+1)*c.q/B-l);
                runs.push_back({i/B,l,l+w});
                left-=w;
            }
            assert(!left);
        }
    }
    return out;
}
