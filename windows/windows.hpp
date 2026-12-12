#pragma once
#include "../speed/period.hpp"
#include <tuple>
#include <memory>
#include <limits>

// Bin order is 1,2,4. Zeros are the unoccupied part of the raw span.
struct Hist {
    I a=0,b=0,c=0;
    I size() const { return a+b+c; }
    I mass() const { return a+2*b+4*c; }
    Hist operator+(Hist v)const{return {a+v.a,b+v.b,c+v.c};}
    Hist operator-(Hist v)const{return {a-v.a,b-v.b,c-v.c};}
    Hist operator*(I k)const{return {a*k,b*k,c*k};}
};
Hist unit(int w){return {w==1,w==2,w==4};}
Hist all(const Problem& s){return {s.counts[0],s.counts[1],s.counts[2]};}
int weight(const Problem& s,I x){return s.a.w[x%s.p]*s.b.w[x%s.q];}
struct Answer {
    I first=-1,span=0;
    Hist bins;
    auto data()const{return make_tuple(first,span,bins.a,bins.b,bins.c);}
    bool operator==(const Answer& v)const{return data()==v.data();}
};
struct Point {I x; Hist before;};
struct Query {bool ranked; I start,width;};
I pop(U u){return __builtin_popcountll(u);}
U low(int n){return n==64?~U(0):(U(1)<<n)-1;}
int bit_at(U u,int k){
    assert(k>=0 && k<pop(u));
    while(k--) u&=u-1;
    return __builtin_ctzll(u);
}

// Compact cyclic local masks. Padding makes an unaligned 64-bit read safe.
struct Packed {
    int p,step;
    vector<U> live,root;
    Packed(const Local& t,bool want_roots):p(t.p),step(64%p),live(p/64+3){
        if(want_roots) root.resize(live.size());
        for(int i=0;i<p+64;i++){
            int w=t.w[i%p];
            live[i/64]|=U(w!=0)<<(i%64);
            if(want_roots) root[i/64]|=U(w==1)<<(i%64);
        }
    }
    static U read(const vector<U>& bits,int i){
        int b=i%64,d=i/64;
        return b?(bits[d]>>b)|(bits[d+1]<<(64-b)):bits[d];
    }
    int next(int x)const{x+=step;return x>=p?x-p:x;}
};
Hist count_block(U live,U u,U v){
    I both=pop(live&u&v),single=pop(live&(u^v));
    return {both,single,pop(live)-both-single};
}

// Shared translation of cyclic requests to intervals. A ranked request
// includes both endpoint survivors and all empty positions between them.
template<class Engine> Answer ask(const Engine& index,Query query){
    auto& s=index.s;
    auto [ranked,start,width]=query;
    if(!width) return {-1,0,{}};
    if(!ranked){
        start%=s.h;
        I rest=width%s.h;
        Hist counts=all(s)*(width/s.h);
        if(rest) counts=counts+index.raw(start,rest);
        return {start,width,counts};
    }
    start%=s.length;
    I finish=start+width-1;
    auto [u,v]=index.endpoints(start,finish%s.length);
    I wraps=finish/s.length;
    Hist counts=all(s)*wraps+v.before-u.before+unit(weight(s,v.x));
    return {u.x,v.x-u.x+1+wraps*s.h,counts};
}

struct Scan {
    const Problem& s;
    unique_ptr<Packed> a,b;
    Scan(const Problem& s,bool pack=true):s(s){
        if(pack){
            a=make_unique<Packed>(s.a,true);
            b=make_unique<Packed>(s.b,true);
        }
    }
    Hist raw(I start,I width)const{
        if(width>s.h/2) return all(s)-raw((start+width)%s.h,s.h-width);
        Hist ans;
        int i=start%s.p,j=start%s.q;
        if(!a){
            while(width--){
                ans=ans+unit(s.a.w[i]*s.b.w[j]);
                if(++i==s.p)i=0;
                if(++j==s.q)j=0;
            }
        }else for(;width>0;width-=64){
            U live=Packed::read(a->live,i)&Packed::read(b->live,j);
            if(width<64) live&=low(width);
            ans=ans+count_block(live,Packed::read(a->root,i),Packed::read(b->root,j));
            i=a->next(i); j=b->next(j);
        }
        return ans;
    }
    pair<Point,Point> endpoints(I first,I last)const {
        const I zero=s.length%2;
        auto fold=[&](I j){return min(j,s.length-1+zero-j);};
        I indices[2]={first,last};
        int order[2]={0,1};
        if(fold(first)>fold(last)) swap(order[0],order[1]);
        Point points[2];
        Hist total;
        int i=0,j=0,next=0;
        for(I z=0;next<2;z+=64){
            U live=Packed::read(a->live,i)&Packed::read(b->live,j);
            U u=Packed::read(a->root,i),v=Packed::read(b->root,j);
            I end=total.size()+pop(live);
            while(next<2 && fold(indices[order[next]])<end){
                int t=order[next++];
                I k=fold(indices[t]);
                int bit=bit_at(live,int(k-total.size()));
                I x=z+bit;
                Hist before=total+count_block(live&low(bit),u,v);
                if(k!=indices[t]){
                    before=all(s)-before-unit(weight(s,x))+unit(weight(s,0));
                    x=s.h-x;
                }
                points[t]={x,before};
            }
            total=total+count_block(live,u,v);
            i=a->next(i);j=b->next(j);
        }
        return {points[0],points[1]};
    }
};

struct Index {
    const Problem& s;
    Rank rank;
    int inv1,inv2;
    vector<int> other;
    vector<I> ones;
    Index(const Problem& s):s(s),rank(s),inv1(inverse(s.p,s.q)),
            inv2(inverse(s.q%s.p,s.p)),ones(positions(s,0)){
        if(!s.b.roots.empty()){
            other.resize(s.p+1);
            for(int x=0;x<s.p;x++) if(s.a.w[x]) other[I(x)*inv2%s.p+1]=1;
            partial_sum(other.begin(),other.end(),other.begin());
        }
    }
    // Restrict the same row count to the (at most two) roots in one component.
    static I hits(const Local& t,int q,int inv,const vector<int>& pref,I z){
        I total=0;
        for(int a:t.roots){
            int start=I(a)*inv%q;
            int end=start+(z+t.p-1-a)/t.p;
            total+=end>q?pref.back()+pref[end-q]:pref[end];
            total-=pref[start];
        }
        return total;
    }
    Hist prefix(I z,I count)const{
        I both=lower_bound(ones.begin(),ones.end(),z)-ones.begin();
        I single=hits(s.a,s.q,inv1,rank.prefix,z)+hits(s.b,s.p,inv2,other,z)-2*both;
        return {both,single,count-single-both};
    }
    Hist raw(I start,I width)const{
        I end=(start+width)%s.h;
        return all(s)*((start+width)/s.h)+prefix(end,rank(end))-prefix(start,rank(start));
    }
    // Search near the proportional estimate first. An exact prefix count
    // gives the residual number to advance or retreat. Cap local work and
    // use bisection if the estimate is too far out.
    Point select(I k)const{
        I z=I(__int128(k)*s.h/s.length),r=rank(z);
        I delta=k-r;
        int direction=delta>=0?1:-1;
        I skip=delta>=0?delta:-delta-1;
        I x=z-(direction<0);
        I budget=I(s.p)+s.q;
        int i=x%s.p,j=x%s.q;
        for(I t=0;t<budget;t++,x+=direction){
            if(s.a.w[i] && s.b.w[j] && skip--==0) return {x,prefix(x,k)};
            i+=direction; j+=direction;
            if(i==s.p)i=0;
            if(i<0)i=s.p-1;
            if(j==s.q)j=0;
            if(j<0)j=s.q-1;
        }
        I lo=0,hi=s.h;
        while(hi-lo>1){
            I mid=(hi+lo)/2;
            if(rank(mid)<=k) lo=mid; else hi=mid;
        }
        return {lo,prefix(lo,k)};
    }
    pair<Point,Point> endpoints(I first,I last)const {
        auto u=select(first);
        return {u,first==last?u:select(last)};
    }
};
