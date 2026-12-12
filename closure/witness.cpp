// Seek a full-period binary projection for each case left by map.cpp.
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using U=uint64_t;
struct Mask { U live, mark; };
struct Component { int p,m; bool square; };
struct Test { int h,q; };
struct Result { int attempt=-1,length=0,markers=0; };
vector<int> primes;
vector<int> divisors(int v){
    vector<int> ds;
    for(int p:primes){
        if(p*p>v) break;
        if(v%p==0){
            ds.push_back(p);
            while(v%p==0) v/=p;
        }
    }
    if(v>1) ds.push_back(v);
    return ds;
}
int local_n(Component f, int trial, vector<unsigned char>& squares){
    int u=1;
    if(!f.square) while(squares[u]) ++u;
    int a=1+trial%(f.p-1);
    return int((U(a)*a%f.m)*u%f.m);
}
vector<Mask> masks(Component f,int trial,int& len,int& marks){
    int m=f.m;
    vector<unsigned char> squares(m);
    for(int i=0;i<m;++i) squares[U(i)*i%m]=1;
    int n=local_n(f,trial,squares);
    vector<Mask> block(m/64+3,{0,0}), result(m);
    int l=0,t=0;
    for(int x=0;x<m+64;x++){
        int z=(U(x)*x+m-n)%m;
        bool v=squares[z], k=v && (!f.square || !z);
        if(x<m){ l+=v;t+=k; }
        block[x/64].live |= U(v)<<(x%64);
        block[x/64].mark |= U(k)<<(x%64);
    }
    len*=l;marks*=t;
    for(int i=0;i<m;i++){
        int a=(64*i)%m, j=a/64, b=a%64;
        auto mask=block[j];
        if(b){
            mask.live=(mask.live>>b)|(block[j+1].live<<(64-b));
            mask.mark=(mask.mark>>b)|(block[j+1].mark<<(64-b));
        }
        result[i]=mask;
    }
    return result;
}
U pack(U bits,U mask){
#ifdef __BMI2__
    return _pext_u64(bits,mask);
#else
    U out=0, place=1;
    while(mask){
        if(bits & (mask & -mask)) out|=place;
        mask&=mask-1; place<<=1;
    }
    return out;
#endif
}
bool repeated(const vector<U>& word,int length,int shift){
    int end=length-shift;
    for(int i=0;i<end;i+=64){
        int j=(i+shift)/64,b=shift%64;
        U v=word[j]>>b;
        if(b) v|=word[j+1]<<(64-b);
        U diff=word[i/64]^v;
        if(end-i<64) diff&=(U(1)<<(end-i))-1;
        if(diff) return false;
    }
    return true;
}
Result seek(Test test){
    vector<Component> fs;
    for(int p:divisors(test.h)){
        int m=1,h=test.h;
        while(h%p==0){h/=p;m*=p;}
        fs.push_back({p,m,test.q%p!=0});
    }
    // Independent local product choices combine to a single N by CRT.
    for(int attempt=0;attempt<2;attempt++){
        int length=1,markers=1;
        vector<vector<Mask>> pieces;
        for(auto f:fs) pieces.push_back(masks(f,attempt,length,markers));
        assert(0<markers && markers<length && length<=test.h);
        auto ds=divisors(gcd(length,markers));
        if(ds.empty()) return {attempt,length,markers};
        vector<U> word(length/64+3,0);
        const Mask *cursor[12], *begin[12], *end[12];
        int k=fs.size();
        assert(k<=12);
        for(int j=0;j<k;j++){
            begin[j]=cursor[j]=pieces[j].data();
            end[j]=begin[j]+pieces[j].size();
        }
        int used=0,ones=0;
        for(int x=0;x<test.h;x+=64){
            U live=~U(0), mark=~U(0);
            for(int j=0;j<k;j++){
                live&=cursor[j]->live;
                mark&=cursor[j]->mark;
                if(++cursor[j]==end[j]) cursor[j]=begin[j];
            }
            if(test.h-x<64) live&=(U(1)<<(test.h-x))-1;
            U bits=pack(mark,live);
            int a=used/64,b=used%64;
            word[a]|=bits<<b;
            if(b) word[a+1]|=bits>>(64-b);
            used+=__builtin_popcountll(live);
            ones+=__builtin_popcountll(bits);
        }
        assert(used==length && ones==markers);
        bool full=true;
        for(int p:ds) if(repeated(word,length,length/p)){full=false;break;}
        if(full) return {attempt,length,markers};
    }
    return {};
}
int main(){
#ifdef NDEBUG
#error Keep assertions enabled
#endif
    for(int p=2;p<=46340;p++){
        bool prime=true;
        for(int r:primes){ if(r*r>p) break; if(p%r==0){prime=false;break;} }
        if(prime) primes.push_back(p);
    }
    int h,q;
    vector<Test> tests;
    while(cin>>h>>q){
        assert(h>1 && h<1000000000 && q>0 && h%q==0);
        tests.push_back({h,q});
    }
    assert(cin.eof() && tests.size()==316563);
    vector<Result> out(tests.size());
    auto start=chrono::steady_clock::now();
    #pragma omp parallel for schedule(dynamic,8)
    for(int i=int(tests.size())-1;i>=0;i--) out[i]=seek(tests[i]);
    int bad=0,changed=0;
    for(size_t i=0;i<tests.size();i++){
        auto [a,l,t]=out[i];
        if(a<0) bad++;
        if(a>0) changed++;
        printf("%d %d %d %d %d\n",tests[i].h,tests[i].q,a,l,t);
    }
    cerr<<tests.size()<<" cases, "<<bad<<" misses, "<<changed<<" retries, "
        <<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" seconds\n";
    return bad!=0;
}
