// Low bit is the oldest edge. Count all words without enumerating the grid.
#include "../scale/common.hpp"
#include "../tails/support.hpp"
using Table=vector<I>;
constexpr int K=16,Size=1<<K,Half=Size/2;
Table words(const vector<int>& a){
    Table out(Size);
    int bits=0,r=a.size();
    for(int j=0;j<r+K-1;j++){
        bits=(bits>>1)|(a[j%r]<<(K-1));
        if(j>=K-1) out[bits]++;
    }
    return out;
}

void supersets(Table& a,int sign){
    for(int bit=1;bit<Size;bit*=2)
        for(int base=0;base<Size;base+=bit+bit)
            for(int k=base;k<base+bit;k++) a[k]+=sign*a[k+bit];
}

Table combine(const vector<int>& a,const vector<int>& d){
    auto x=words(a),y=words(d);
    supersets(x,1);
    supersets(y,1);
    for(int i=0;i<Size;i++) x[i]*=y[i];
    supersets(x,-1);
    return x;
}

int main(int argc,char**){
    bool check=argc>1;
    if(!check){
        cout<<"id,p,q,N,starts,events,words,flipped_contexts,flipped_starts,extra_correct,info_bits";
        for(int k=1;k<K;k++) cout<<",gap"<<k;
        cout<<",longer\n";
    }
    Case c;
    int tested=0;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        int p=c.p,q=c.q;
        I h=I(p)*q;
        Cycles m(c);
        m.a.resize(p);
        for(int& z:m.delta) z=abs(z);
        auto hist=combine(m.a,m.delta);
        if(check){
            auto a=support(p,c.n),b=support(q,c.n);
            vector<int> x(h);
            for(int i=0;i<h;i++) for(int j=0;j<p;j++) x[i]+=a[(i+j)%p]*b[(i+j)%q];
            vector<int> flags(h);
            for(int i=0;i<h;i++) flags[i]=x[i]!=x[(i+1)%h];
            assert(hist==words(flags));
            tested++;
            continue;
        }
        assert(accumulate(hist.begin(),hist.end(),I(0))==h);
        assert(*min_element(hist.begin(),hist.end())>=0);
        I events=0,flips=0,moved=0,correct=0,occupied=0;
        array<I,K+1> gaps{};
        for(int j=0;j<Size;j++){
            occupied+=hist[j]>0;
            if(j&1){
                events+=hist[j];
                gaps[j==1?K:__builtin_ctz(j-1)]+=hist[j];
            }
        }
        assert(events==I(count(m.a.begin(),m.a.end(),1))*count(m.delta.begin(),m.delta.end(),1));
        double info=0;
        for(int j=0;j<Half;j++){
            I n0=hist[j],n1=hist[j+Half],n=n0+n1;
            if(n1>n0){ flips++; moved+=n; correct+=n1-n0; }
            if(n0) info+=double(n0)/h*log2(double(n0)/n*h/(h-events));
            if(n1) info+=double(n1)/h*log2(double(n1)/n*h/events);
        }
        cout<<c.id<<','<<p<<','<<q<<','<<c.n<<','<<h<<','<<events<<','<<occupied<<','
            <<flips<<','<<moved<<','<<correct<<','<<fixed<<setprecision(12)<<info;
        for(int k=1;k<=K;k++) cout<<','<<gaps[k];
        cout<<'\n';
    }
    if(check) cout<<tested<<" complete word tables checked\n";
}
