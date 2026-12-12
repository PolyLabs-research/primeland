// Compare full histograms. Only the run walk packs the change positions.
#include "../scale/common.hpp"
#include "../tails/support.hpp"
#include <fstream>
using Hist = vector<I>;

template<int method>
Hist histogram(const Case& c){
    const int p=c.p,q=c.q;
    const I h=I(p)*q,origin=method?h+(1-p)/2:0,length=method?h/2+1:h;
    vector<int> a,b;
    if constexpr(method==0){
        a=support(p,c.n);
        b=support(q,c.n);
    }else{
        Cycles m(c);
        a=move(m.a);
        b=move(m.b);
    }
    a.resize(p+q);
    for(int i=p;i<p+q;i++) a[i]=a[i-p];
    vector<int> delta(q);
    for(int y=0;y<q;y++) delta[y]=b[(y+p)%q]-b[y];
    Bits mask(a,p,method==2?p+q:0);
    vector<U> changes((q+63)/64);
    if constexpr(method==2){
        for(int y=0;y<q;y++) changes[y/64]|=U(delta[y]!=0)<<(y%64);
    }
    auto direct=[&](I x){
        int sum=0;
        for(int i=0;i<p;i++) sum+=a[x%p+i]*b[(x+i)%q];
        return sum;
    };
    Hist total(p+1);
    #pragma omp parallel
    {
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        I left=origin+length*k/n,right=origin+length*(k+1)/n;
        Hist partial(p+1);
        int value=direct(left);
        for(I pos=left;pos<right;){
            int i=pos%p,j=pos%q,len=min<I>(right-pos,q-j);
            if constexpr(method==2){
                int last=0;
                for(int t=0;t<len;){
                    int offset=(j+t)%64;
                    int width=min(64-offset,len-t);
                    U word=mask.word(i+t)&(changes[(j+t)/64]>>offset);
                    if(width<64) word&=(U(1)<<width)-1;
                    while(word){
                        int hit=t+__builtin_ctzll(word);
                        partial[value]+=hit+1-last;
                        last=hit+1;
                        value+=delta[j+hit];
                        word&=word-1;
                    }
                    t+=width;
                }
                if(last<len) partial[value]+=len-last;
            }else{
                for(int t=0;t<len;t++){
                    partial[value]++;
                    value+=a[i+t]*delta[j+t];
                }
            }
            pos+=len;
        }
        assert(value==direct(right));
        #pragma omp critical
        for(int i=0;i<=p;i++) total[i]+=partial[i];
    }
    if constexpr(method!=0){
        for(auto& v:total) v*=2;
        total[direct(origin)]--;
    }
    return total;
}

int main(int argc,char** argv){
    assert(argc==2);
    ofstream bins(argv[1]);
    bins<<"id,count,frequency\n";
    Case c;
    const char* names[]={"full","fold","runs"};
    cout<<"id,rep,slot,method,seconds\n";
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        if(c.e!=10) continue;
        Hist ref;
        for(int rep=0;rep<3;rep++) for(int slot=0;slot<3;slot++){
            int method=(c.id+rep+slot)%3;
            auto begin=chrono::steady_clock::now();
            auto h=method==0?histogram<0>(c):method==1?histogram<1>(c):histogram<2>(c);
            double t=chrono::duration<double>(chrono::steady_clock::now()-begin).count();
            if(ref.empty()) ref=h;
            assert(ref==h);
            cout<<c.id<<','<<rep<<','<<slot<<','<<names[method]<<','<<fixed<<setprecision(9)<<t<<endl;
        }
        for(int x=0;x<=c.p;x++) if(ref[x]) bins<<c.id<<','<<x<<','<<ref[x]<<'\n';
    }
    assert(bins.good());
}
