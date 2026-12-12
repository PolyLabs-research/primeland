// Correlation tables and integer transform from the original moment engine.
// Only the lookup indices vary between draws in a fixed square class.
#define main previous_moments
#include "../limits/moments.cpp"
#undef main
#include <array>

using Tables=array<vector<int>,2>;

static int symbol(int r,I x){
    I y=1;
    x%=r;
    for(int k=(r-1)/2;k;k/=2){
        if(k&1) y=y*x%r;
        x=x*x%r;
    }
    return y==1?1:y==r-1?-1:0;
}

struct Cycle {
    int r;
    int bases[2]={1,2};
    Tables c;
    explicit Cycle(int prime):r(prime){
        while(symbol(r,bases[1])!=-1) ++bases[1];
        for(int j=0;j<2;j++){
            auto mask=support(r,bases[j]);
            c[j]=pairs_at_distance(mask,false);
            c[j].shrink_to_fit();
            assert(c[j][0]==(r+1)/2-j);
        }
    }
    const vector<int>& lookup(I N,int u) const {
        assert(u>0 && u<=r/2);
        int sign=symbol(r,N);
        assert(sign!=0);
        int j=sign<0;
        assert((N%r*u%r)*u%r==bases[j]);
        return c[j];
    }
};

int main(){
    int p,q;
    if(!(cin>>p>>q) || p<3 || p>=q || q>(1<<25)) return 2;
    Cycle first(p),last(q);
    int u,v;
    I N;
    while(cin>>N>>u>>v){
        const auto& a=first.lookup(N,u);
        const auto& b=last.lookup(N,v);
        Wide second=Wide(p)*a[0]*b[0],long_sq=Wide(p)*b[0];
        int x=0,y=0;
        for(int d=1;d<p;d++){
            x+=u;
            if(x>=p) x-=p;
            y+=v;
            if(y>=q) y-=q;
            I z=2*I(p-d)*b[y];
            long_sq+=z;
            second+=Wide(z)*a[x];
        }
        cout<<N<<' '<<a[0]<<' '<<b[0]<<' '<<decimal(second)<<' '<<decimal(long_sq)<<'\n';
    }
}
