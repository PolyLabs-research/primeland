// Compare a direct scan with the ordered-pair and prefix-function audit.
#define FIXED_STUDY
#include "symmetry_audit.cpp"
#include <cstring>

vector<int> divisors(int v) {
    vector<int> result;
    for(int p=2;p<=v;p++) if(v%p==0) {
        result.push_back(p);
        while(v%p==0) v/=p;
    }
    return result;
}

string study(int p, int q) {
    int m=p*q;
    auto primes=divisors(m);
    auto audit=scan(m,primes,q);
    int length=(p+1)/2, expected=(p-1)/2;
    vector<int> valid(m,1);
    for(int r:primes) {
        if(r!=p) {
            length*=(r-1)/2;
            expected*=(r-1)/2;
        }
        vector<int> square(r);
        for(int i=1;i<r;i++) square[i*i%r]=1;
        for(int n=1;n<m;n++) if(n%r==0 || square[n%r]!=(r==p)) valid[n]=0;
    }
    assert(audit.constant==0 && audit.variable==expected);
    vector<int> x2((m+1)/2);
    vector<unsigned char> hist(2*m), seq(m);
    for(int i=0;i<m;i++) {
        int z=1LL*i*i%m;
        hist[z]++;
        if(i<=(m-1)/2) x2[i]=z;
    }
    copy_n(hist.data(),m,hist.data()+m);
    auto candidates=divisors(length);
    int witness=0, count=0;
    vector<tuple<int,int,int,int>> short_lists;
    for(int n=1;n<m;n++) if(valid[n]) {
        count++;
        auto weights=hist.data()+m-n;
        int h=0;
        for(int z:x2) {
            unsigned char w=weights[z];
            seq[h]=w;
            h+=w!=0;
        }
        int centre=weights[0]!=0;
        assert(2*h-centre==length);
        reverse_copy(seq.begin()+centre,seq.begin()+h,seq.begin()+h);
        int d=length;
        for(int r:candidates)
            while(d%r==0 && memcmp(seq.data(),seq.data()+d/r,d-d/r)==0) d/=r;
        if(d<length) short_lists.emplace_back(q,n,length,d);
        else if(!witness) witness=n;
    }
    assert(count==expected && short_lists==audit.exceptions);
    ostringstream out;
    out<<p<<','<<q<<','<<length<<','<<count<<','<<witness;
    for(auto [b,n,l,d]:short_lists) out<<','<<n<<','<<d;
    return out.str();
}

int main() {
#ifdef NDEBUG
#error Assertions must be enabled
#endif
    vector<pair<int,int>> jobs;
    int p,q;
    while(cin>>p>>q) jobs.emplace_back(p,q);
    vector<string> results(jobs.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<int(jobs.size());i++) results[i]=study(jobs[i].first,jobs[i].second);
    for(const auto& line:results) cout<<line<<'\n';
}
