// Reuse the previously checked additive autocorrelation on the two seed masks.
#define main previous_moments
#include "../limits/moments.cpp"
#undef main
#include <array>
#include <omp.h>

// Cyclic correlation in multiplicative order. Inputs have length (r-1)/2.
// Two exact integer transforms are enough for the signed products.
template<int P>
struct Modular{
    static int times(int a,int b){return I(a)*b%P;}
    static int powi(int x,int k){
        int z=1;
        for(;k;k>>=1,x=times(x,x)) if(k&1) z=times(z,x);
        return z;
    }
    static int plus(int a,int b){return a+b>=P?a+b-P:a+b;}
    static int minus(int a,int b){return a<b?a-b+P:a-b;}
    static void transform(vector<int>& a,bool inverse){
        int n=a.size();
        assert((P-1)%n==0 && powi(3,(P-1)/2)==P-1);
        for(int i=1,j=0;i<n;i++){
            int m=n/2;
            for(;j&m;m>>=1) j^=m;
            j^=m;
            if(i<j) swap(a[i],a[j]);
        }
        vector<int> roots(n/2);
        for(int step=2;step<=n;step*=2){
            int z=powi(3,(P-1)/step);
            if(inverse) z=powi(z,P-2);
            roots[0]=1;
            for(int j=1;j<step/2;j++) roots[j]=times(roots[j-1],z);
            for(int k=0;k<n;k+=step) for(int j=0;j<step/2;j++){
                int u=a[k+j],v=times(a[k+j+step/2],roots[j]);
                a[k+j]=plus(u,v);
                a[k+j+step/2]=minus(u,v);
            }
        }
        if(inverse){
            int z=powi(n,P-2);
            for(int& v:a) v=times(v,z);
        }
    }
    static vector<int> corr(const vector<int>& x){
        int m=x.size(),n=1;
        while(n<2*m) n*=2;
        vector<int> a(n);
        for(int j=0;j<m;j++) a[j]=(x[j]%P+P)%P;
        transform(a,false);
        for(int j=0;j<=n/2;j++){
            int k=(n-j)%n;
            a[j]=a[k]=times(a[j],a[k]);
        }
        transform(a,true);
        vector<int> c(m);
        c[0]=a[0];
        for(int j=1;j<m;j++) c[j]=plus(a[j],a[n-m+j]);
        return c;
    }
};

static constexpr int P1=469762049,P2=998244353;
static I combine(I a,I b){
    static I inv=Modular<P2>::powi(P1,P2-2);
    I t=a+I(P1)*(((b-a+P2)*inv)%P2);
    return t>I(P1)*P2/2?t-I(P1)*P2:t;
}

static int expmod(I x,int k,int r){
    I z=1;
    for(;k;k>>=1,x=x*x%r) if(k&1) z=z*x%r;
    return z;
}
static int generator(int r){
    vector<int> factors;
    int m=r-1;
    for(int d=2;d<=m/d;d++) if(m%d==0){
        factors.push_back(d);
        do m/=d; while(m%d==0);
    }
    if(m>1) factors.push_back(m);
    for(int g=2;g<r;g++){
        bool valid=true;
        for(int f:factors) if(expmod(g,(r-1)/f,r)==1) valid=false;
        if(valid) return g;
    }
    abort();
}

using Pair=array<I,2>;
struct Kernel{
    int r,m;
    vector<int> logs;
    vector<Pair> c;
    Pair energy{};
    explicit Kernel(int prime,bool full):r(prime),m((r-1)/2){
        assert(3<=r && r<=(1<<25));
        int g=generator(r);
        if(full){
            assert(r<=2400000);
            logs.assign(r,-1);
            c.resize(2*m);
            int d=1;
            for(int i=0;i<m;i++){
                assert(logs[d]<0 && logs[r-d]<0);
                logs[d]=logs[r-d]=i;
                d=I(d)*g%r;
            }
            assert(d==r-1);
        }
        for(int k=0;k<2;k++){
            // g is a nonsquare. The two seeds cover disjoint square classes.
            auto a=pairs_at_distance(support(r,k?g:1),false);
            vector<int> seq(full?m:0);
            I mean=0;
            for(int d=1;d<=m;d++){
                int v=4*a[d]-(r+(k?-3:1));
                energy[k]+=I(v)*v;
                mean+=v;
                if(full) seq[logs[d]]=v;
            }
            assert(!mean && energy[k]<4*I(r)*r);
            if(!full) continue;
            auto u=Modular<P1>::corr(seq),v=Modular<P2>::corr(seq);
            I sum=0;
            for(int i=0;i<m;i++){
                I x=combine(u[i],v[i]);
                assert(abs(x)<=energy[k]);
                c[i][k]=c[i+m][k]=x;
                sum+=x;
            }
            assert(!sum && c[0][k]==energy[k]);
            for(int i=0;i<m;i++) assert(c[i][k]==c[m-i][k]);
        }
    }
};

// Sum rows in base 2^40. Each row fits signed 128-bit, the full sum may not.
constexpr I radix=I(1)<<40;
struct Total{
    Wide hi=0,lo=0;
    void push(Wide x,I w){
        hi+=(x/radix)*w;
        lo+=(x%radix)*w;
    }
    void print() const{
        Wide h=hi+lo/radix,l=lo%radix;
        if(l<0){l+=radix;h--;}
        assert(h>=0);
        cout<<' '<<decimal(h)<<' '<<decimal(l);
    }
};
static void sum_pairs(const Kernel& a,const Kernel& b){
    const int p=a.r;
    assert(p<=1000000 && b.r<=2400000);
    vector<array<Total,4>> pieces(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic,32)
    for(int d=1;d<p;d++){
        auto x=a.c.data()+a.m-a.logs[d];
        auto y=b.c.data()+b.m-b.logs[d];
        Wide row[4]={};
        for(int e=d+1;e<p;e++){
            Pair u=x[a.logs[e]],v=y[b.logs[e]];
            I w=p-e;
            I h=u[0]*w,k=u[1]*w;
            row[0]+=Wide(h)*v[0];
            row[1]+=Wide(h)*v[1];
            row[2]+=Wide(k)*v[0];
            row[3]+=Wide(k)*v[1];
        }
        auto& part=pieces[omp_get_thread_num()];
        for(int j=0;j<4;j++){
            part[j].push(row[j],2*I(p-d));
            part[j].push(Wide(a.energy[j/2])*b.energy[j%2],I(p-d)*(p-d));
        }
    }
    for(int j=0;j<4;j++){
        Total sum;
        for(auto& part:pieces){sum.hi+=part[j].hi;sum.lo+=part[j].lo;}
        sum.print();
    }
}

int main(){
    for(int modp:{P1,P2}) for(int d=2;d<=modp/d;d++) assert(modp%d);
    int p,q,full;
    while(cin>>p>>q>>full){
        assert(p<q && (full==0 || full==1));
        Kernel a(p,full),b(q,full);
        cout<<p<<' '<<q<<' '<<a.energy[0]<<' '<<a.energy[1]
            <<' '<<b.energy[0]<<' '<<b.energy[1];
        if(full) sum_pairs(a,b);
        cout<<endl;
    }
}
