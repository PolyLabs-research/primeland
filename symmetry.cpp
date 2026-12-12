// Exhaust odd squarefree moduli from the accompanying symmetry study.
// Build with g++ -O3 -std=c++17 -fopenmp symmetry.cpp -o /tmp/primeland-symmetry
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;

vector<int> factors(int n) {
    vector<int> out;
    for(int p=2;p*p<=n;p++) if(n%p==0) {
        out.push_back(p);
        while(n%p==0) n/=p;
    }
    if(n>1) out.push_back(n);
    return out;
}

struct Profile {
    int b=1, length=1, divisor=1, cases=0, short_lists=0;
    bool active=false;
    vector<int> possible;
};

string scan(int m) {
    const auto primes=factors(m);
    vector<Profile> table(1<<primes.size());
    vector<int> types(m,0);
    for(int j=0;j<(int)primes.size();j++) {
        int p=primes[j], b=(p-1)/2;
        vector<bool> square(p);
        for(int x=1;x<p;x++) square[x*x%p]=true;
        for(int n=0;n<m;n++) {
            if(n%p==0) types[n]=-1;
            else if(types[n]>=0 && !square[n%p]) types[n]|=1<<j;
        }
        for(int k=0;k<(int)table.size();k++) {
            Profile& t=table[k];
            if(k & (1<<j)) {
                t.b*=p; t.length*=b; t.divisor*=b;
            } else {
                t.length*=b+1;
                if(p%4==3) t.divisor*=2;
                if(p>3) t.active=true;
            }
        }
    }
    for(auto& t:table) t.possible=factors(t.divisor);
    vector<uint8_t> hist(2*m), seq(m);
    vector<int> squares((m+1)/2);
    for(int x=0;x<m;x++) {
        int z=int(1LL*x*x%m);
        hist[z]++;
        if(x<=(m-1)/2) squares[x]=z;
    }
    copy_n(hist.data(),m,hist.data()+m);
    ostringstream output;
    for(int n=1;n<m;n++) {
        if(types[n]<0) continue;
        auto& t=table[types[n]];
        t.cases++;
        const uint8_t* weights=hist.data()+m-n;
        // The points at x and -x have identical weights.
        int h=0;
        for(int z:squares) {
            uint8_t w=weights[z];
            seq[h]=w;
            h+=(w!=0);
        }
        const int centre=(weights[0]!=0);
        const int len=2*h-centre;
        assert(len==t.length);
        int freq[65]={};
        for(int i=0;i<h;i++) freq[seq[i]]+=2;
        if(centre) freq[seq[0]]--;
        int g=0;
        for(int i=1;i<=64;i*=2) g=gcd(g,freq[i]);
        assert(g==t.divisor);
        if(!t.active || g==1) continue;
        reverse_copy(seq.begin()+centre,seq.begin()+h,seq.begin()+h);
        int period=len;
        for(int p:t.possible) {
            while(period%p==0 && memcmp(seq.data(),seq.data()+period/p,period-period/p)==0)
                period/=p;
        }
        if(period<len) {
            t.short_lists++;
            output<<"E,"<<m<<','<<t.b<<','<<n<<','<<len<<','<<period<<'\n';
        }
    }
    for(auto& t:table)
        output<<"P,"<<m<<','<<t.b<<','<<t.length<<','<<t.divisor<<','<<t.cases<<','<<t.short_lists<<'\n';
    return output.str();
}

int main() {
#ifdef NDEBUG
#error Assertions are required for the study
#endif
    vector<int> moduli;
    for(int m=3;m<=160000;m+=2) {
        auto ps=factors(m);
        int r=ps.size();
        if(ps.back()>43 || accumulate(ps.begin(),ps.end(),1,multiplies<int>())!=m) continue;
        if(ps[0]==3 ? (r>1 && r<=5 && m<=45000) :
           ((r<=4 && m<=50000) || r==5)) moduli.push_back(m);
    }
    vector<string> results(moduli.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=int(moduli.size())-1;i>=0;i--) results[i]=scan(moduli[i]);
    for(const auto& result:results) cout<<result;
}
