// Exact period methods for H = pq, 5 <= p < q odd primes, gcd(H,N) = 1.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <vector>
using namespace std;
using I = int64_t;
using U = uint64_t;

struct Local {
    int p, count=0;
    vector<unsigned char> w;
    vector<int> roots;
    Local(int p, I n):p(p),w(p) {
        // Successive squares differ by successive odd integers.
        vector<unsigned char> histogram(p);
        int z=0;
        for(int x=0;x<p;x++){
            ++histogram[z];
            z+=2*x+1;
            if(z>=p) z-=p;
            if(z>=p) z-=p;
        }
        z=(p-n%p)%p;
        for(int x=0;x<p;x++){
            w[x]=histogram[z];
            count+=w[x]>0;
            if(w[x]==1) roots.push_back(x);
            z+=2*x+1;
            if(z>=p) z-=p;
            if(z>=p) z-=p;
        }
    }
};
int smaller(I h){
    for(int i=3;I(i)*i<=h;i+=2) if(h%i==0) return i;
    return 0;
}
struct Problem {
    I h;
    int p,q;
    Local a,b;
    I length,limit;
    array<I,3> counts;
    Problem(I h,I n):h(h),p(smaller(h)),q(h/p),a(p,n),b(q,n){
        I u=a.roots.size(),v=b.roots.size(),x=a.count-u,y=b.count-v;
        length=I(a.count)*b.count;
        counts={u*v,u*y+x*v,x*y}; // weights 1, 2, 4
        limit=gcd(counts[0],gcd(counts[1],counts[2]));
        int odd=0;
        for(I c:counts) odd+=int((c/limit)%2);
        if(limit%2==0 && odd>1) limit/=2;
        if(!u && !v) limit=0; // constant
    }
};

// Prime powers can be checked separately. The valid copy counts are exactly
// the divisors of the largest valid count.
template<class Test> I find_period(I length,I bound,Test holds){
    I copies=1;
    for(I r=2;r<=bound;r++){
        if(r*r>bound) r=bound;
        if(bound%r) continue;
        I k=1;
        bool possible=true;
        do {
            k*=r;
            bound/=r;
            possible=possible && holds(k);
            if(possible) copies*=r;
        } while(bound%r==0);
    }
    return length/copies;
}

struct Stream {
    const Problem& s;
    int i,j;
    Stream(const Problem& s,I start):s(s),i(start%s.p),j(start%s.q){}
    template<int step> int next(){
        for(;;){
            int w=s.a.w[i]*s.b.w[j];
            i+=step;j+=step;
            if constexpr(step==1){
                if(i==s.p) i=0;
                if(j==s.q) j=0;
            }else{
                if(i<0) i=s.p-1;
                if(j<0) j=s.q-1;
            }
            if(w) return w;
        }
    }
};
I mirror(const Problem& s){
    // The first half must read the same backwards. Return the first
    // mismatching survivor offset, or -1 for a match.
    Stream front(s,0),back(s,s.h/2);
    for(I i=0;i<s.length/4;i++)
        if(front.next<1>()!=back.next<-1>()) return i;
    return -1;
}

using Lists=array<vector<I>,2>;
bool aligned(const Lists& lists,I length,I k){
    for(auto& a:lists){
        I d=I(a.size())/k;
        for(I j=d;j<I(a.size());j++)
            if(a[j]-a[j-d]!=length/k) return false;
    }
    return true;
}

struct Window { U live=0,root=0; };
struct Masks {
    int p,j=0,step;
    vector<Window> at;
    Masks(const Local& a):p(a.p),step(64%p),at(p){
        Window v;
        for(int i=p+62;i>=0;i--){
            int w=a.w[i%p];
            v.live=(v.live<<1)|(w!=0);
            v.root=(v.root<<1)|(w==1);
            if(i<p) at[i]=v;
        }
    }
    Window next(){
        Window v=at[j]; j+=step;
        if(j>=p) j-=p;
        return v;
    }
};
Lists direct(const Problem& s){
    // Both non-default classes are stored by rank. Zero, when present, has
    // weight four, so it never needs to be reflected in the stored lists.
    Lists out;
    for(int i:{0,1}) out[i].reserve(s.counts[i]);
    I rank=0,half=s.h/2+1;
    if(s.h<4096){
        int i=0,j=0;
        for(I x=0;x<half;x++){
            int w=s.a.w[i]*s.b.w[j];
            if(w==1 || w==2) out[w-1].push_back(rank);
            rank+=w!=0;
            if(++i==s.p) i=0;
            if(++j==s.q) j=0;
        }
    }else{
        Masks a(s.a),b(s.b);
        for(I x=0;x<half;x+=64){
            Window u=a.next(),v=b.next();
            U live=u.live&v.live;
            if(half-x<64) live&=(U(1)<<(half-x))-1;
            U special=live&(u.root|v.root);
            while(special){
                U bit=special&-special;
                int cls=!(bit&u.root&v.root);
                out[cls].push_back(rank+__builtin_popcountll(live&(bit-1)));
                special&=special-1;
            }
            rank+=__builtin_popcountll(live);
        }
    }
    assert(rank==(s.length+1)/2);
    for(int i:{0,1}){
        auto& a=out[i];
        for(int j=int(a.size())-1;j>=0;j--) a.push_back(s.length-1+(s.length%2)-a[j]);
        assert(I(a.size())==s.counts[i]);
    }
    return out;
}

int inverse(int a,int m){
    I u=1,v=0;
    int b=m;
    while(b){
        int t=a/b;
        a-=t*b; swap(a,b);
        u-=t*v; swap(u,v);
    }
    assert(a==1);
    return int((u%m+m)%m);
}

// Positions of each non-default weight. The two roots at one prime each
// generate an increasing progression. Merge those streams in raw order.
vector<I> positions(const Problem& s,int cls){
    vector<I> out;
    out.reserve(s.counts[cls]);
    if(cls==0 && s.counts[0]){
        int inv=inverse(s.p,s.q);
        for(int a:s.a.roots) for(int b:s.b.roots)
            out.push_back(a+s.p*((I(b-a+s.q)*inv)%s.q));
        sort(out.begin(),out.end());
    }else if(cls==1){
        auto append=[&](const Local& a,const Local& b){
            if(a.roots.empty()) return;
            int i=a.roots[0]%b.p,j=a.roots[1]%b.p;
            int step=a.p%b.p;
            for(I base=0;base<s.h;base+=a.p){
                if(b.w[i]==2) out.push_back(base+a.roots[0]);
                if(b.w[j]==2) out.push_back(base+a.roots[1]);
                i+=step; j+=step;
                if(i>=b.p) i-=b.p;
                if(j>=b.p) j-=b.p;
            }
        };
        append(s.a,s.b);
        auto cut=out.size();
        append(s.b,s.a);
        if(cut && cut<out.size()) inplace_merge(out.begin(),out.begin()+cut,out.end());
    }
    assert(I(out.size())==s.counts[cls]);
    return out;
}

struct Rank {
    const Problem& s;
    vector<pair<int,int>> starts;
    vector<int> prefix;
    Rank(const Problem& s):s(s),prefix(s.q+1) {
        // x=a+pj, j=(b-a)/p modulo q.
        int inv=inverse(s.p,s.q);
        for(int b=0;b<s.q;b++) if(s.b.w[b]) prefix[I(b)*inv%s.q+1]=1;
        partial_sum(prefix.begin(),prefix.end(),prefix.begin());
        starts.reserve(s.a.count);
        for(int a=0;a<s.p;a++) if(s.a.w[a]) starts.emplace_back(a,I(a)*inv%s.q);
    }
    I operator()(I z) const {
        int rows=z/s.p,rem=z%s.p;
        I total=0;
        for(auto [a,i]:starts){
            int end=i+rows+(a<rem);
            total-=prefix[i];
            total+=end>s.q?prefix.back()+prefix[end-s.q]:prefix[end];
        }
        return total;
    }
};

I by_rank(const Problem& s,I bound){
    Rank rank(s);
    Lists at,cache;
    return find_period(s.length,bound,[&](I k){
        for(int cls:{0,1}){
            if(!s.counts[cls]) continue;
            if(at[cls].empty()){
                at[cls]=positions(s,cls);
                cache[cls].assign(at[cls].size(),-1);
            }
            auto get=[&](I j){
                auto& r=cache[cls][j];
                if(r<0) r=rank(at[cls][j]);
                return r;
            };
            I d=s.counts[cls]/k;
            for(I i=d;i<s.counts[cls];i++)
                if(get(i)-get(i-d)!=s.length/k) return false;
        }
        return true;
    });
}

I paired(const Problem& s,I bound){
    auto points=positions(s,s.counts[0]?0:1);
    return find_period(s.length,bound,[&](I k){
        Stream x(s,points[0]),y(s,points[points.size()/k]);
        for(I i=0;i<s.length;i++)
            if(x.next<1>()!=y.next<1>()) return false;
        return true;
    });
}

enum Method {SCAN, MIRROR_SCAN, RANK, MIRROR_RANK, PAIRED};
__attribute__((noinline)) I solve(I h,I n,Method method){
    Problem s(h,n);
    if(s.limit==0) return 1;
    I bound=s.limit;
    if(method==MIRROR_SCAN || method==MIRROR_RANK || method==PAIRED){
        if(bound%2==0 && mirror(s)>=0) while(bound%2==0) bound/=2;
    }
    if(bound==1) return s.length;
    if(method==RANK || method==MIRROR_RANK) return by_rank(s,bound);
    if(method==PAIRED) return paired(s,bound);
    auto lists=direct(s);
    return find_period(s.length,bound,[&](I k){return aligned(lists,s.length,k);});
}
