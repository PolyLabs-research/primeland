// Counts on a cyclic interval of the intersection of two periodic sets.
#include "../speed/period.hpp"
#include <iostream>
#include <sstream>
#include <string>
#include <random>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
struct Job {
    int id,e,p,q,trials;
    I n,l;
    U seed;
    string shape,kind;
    vector<int> widths;
};
using Hist=vector<I>;
void emit(ostream& out,char mode,int id,int width,const Hist& hist){
    out<<mode<<' '<<id<<' '<<width;
    for(size_t j=0;j<hist.size();j++) if(hist[j]) out<<' '<<j<<':'<<hist[j];
    out<<'\n';
}
Hist roll(const vector<unsigned char>& v,int k){
    int len=v.size();
    Hist hist(k+1);
    int sum=0;
    for(int j=0;j<k;j++) sum+=v[j%len]!=0;
    int end=k%len;
    for(int i=0;i<len;i++){
        ++hist[sum];
        sum+=(v[end]!=0)-(v[i]!=0);
        if(++end==len) end=0;
    }
    return hist;
}
// For each subset T count how many starts contain every required bit of T.
// Binomial inversion recovers the histogram of intersection sizes exactly.
vector<int> supersets(const Local& a,int k){
    vector<int> hist(1<<k);
    int bits=0;
    for(int j=0;j<k;j++) bits|=(a.w[j%a.p]!=0)<<j;
    for(int i=0;i<a.p;i++){
        hist[bits]++;
        bits=(bits>>1)|((a.w[(i+k)%a.p]!=0)<<(k-1));
    }
    for(int step=1;step<(1<<k);step*=2)
        for(int i=0;i<(1<<k);i+=step*2)
            for(int j=i;j<i+step;j++) hist[j]+=hist[j+step];
    return hist;
}
Hist exact(const Local& a,const Local& b,int k){
    auto u=supersets(a,k),v=supersets(b,k);
    vector<__int128_t> sums(k+1);
    for(int i=0;i<(1<<k);i++) sums[__builtin_popcount(i)]+=I(u[i])*v[i];
    Hist out(k+1);
    for(int j=k;j>=0;j--){
        assert(sums[j]>=0 && sums[j]<=I(a.p)*b.p);
        out[j]=sums[j];
        I choose=1;
        for(int i=0;i<j;i++){
            sums[i]-=choose*out[j];
            choose=choose*(j-i)/(i+1);
        }
    }
    assert(accumulate(out.begin(),out.end(),I(0))==I(a.p)*b.p);
    return out;
}
vector<U> pack(const Local& a,int extra){
    vector<U> bits((a.p+extra)/64+3);
    for(int i=0;i<a.p+extra;i++) bits[i/64]|=U(a.w[i%a.p]!=0)<<(i%64);
    return bits;
}
inline U get(const U* x,int r){
    return r ? (x[0]>>r)|(x[1]<<(64-r)) : x[0];
}
U draw(mt19937_64& rng,U h){
    U v;
    do v=rng(); while(v<(-h)%h);
    return v%h;
}
void sample(const Job& job,const Local& a,const Local& b,ostream& out){
    auto& widths=job.widths;
    auto left=pack(a,widths.back()),right=pack(b,widths.back());
    vector<Hist> hist;
    for(int k:widths) hist.emplace_back(k+1,0);
    mt19937_64 rng(job.seed);
    for(int t=0;t<job.trials;t++){
        U x=draw(rng,U(a.p)*b.p);
        int i=x%a.p,j=x%b.p;
        const U *u=left.data()+i/64,*v=right.data()+j/64;
        int s=i%64,r=j%64;
        int count=0,word=0;
        for(size_t d=0;d<widths.size();d++){
            int k=widths[d],end=k/64;
            for(;word<end;word++)
                count+=__builtin_popcountll(get(u+word,s)&get(v+word,r));
            int f=count;
            if(k%64) f+=__builtin_popcountll(get(u+word,s)&get(v+word,r)&((U(1)<<(k%64))-1));
            ++hist[d][f];
            if(t<3){
                int truth=0;
                for(int l=0;l<k;l++) truth+=a.w[(i+l)%a.p] && b.w[(j+l)%b.p];
                assert(f==truth);
            }
        }
    }
    for(size_t d=0;d<widths.size();d++) emit(out,'S',job.id,widths[d],hist[d]);
}
string compute(const Job& job){
    Local a(job.p,job.n),b(job.q,job.n);
    assert(I(a.count)*b.count==job.l);
    ostringstream out;
    if(job.shape=="fresh"){
        emit(out,'Q',job.id,job.p,roll(b.w,job.p));
        sample(job,a,b,out);
        return out.str();
    }
    if(job.shape=="balanced") emit(out,'Q',job.id,job.p,roll(b.w,job.p));
    auto small=exact(a,b,20);
    emit(out,'E',job.id,20,small);
    for(int k:job.widths) emit(out,'P',job.id,k,roll(a.w,k));
    if(job.trials){
        sample(job,a,b,out);
    }else{
        int h=job.p*job.q;
        vector<unsigned char> v(h);
        for(int i=0;i<h;i++) v[i]=a.w[i%a.p] && b.w[i%b.p];
        for(int k:job.widths){
            auto c=roll(v,k);
            if(k==20) assert(small==c);
            else emit(out,'E',job.id,k,c);
        }
    }
    return out.str();
}
int main(){
    vector<Job> jobs;
    Job j;
    int m;
    while(cin>>j.id>>j.shape>>j.e>>j.p>>j.q>>j.kind>>j.n>>j.l>>j.trials>>j.seed>>m){
        j.widths.resize(m);
        for(auto& k:j.widths) cin>>k;
        jobs.push_back(j);
    }
    assert(cin.eof() && (jobs.size()==108 || jobs.size()==192));
    vector<string> results(jobs.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=int(jobs.size())-1;i>=0;i--) results[i]=compute(jobs[i]);
    for(auto& r:results) cout<<r;
}
