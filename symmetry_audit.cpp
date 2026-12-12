// Independent full scan from ordered pairs at the local primes. C++17 with OpenMP.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <tuple>
#include <vector>
using namespace std;

using Bits=uint64_t;
struct Masks {
    vector<Bits> keep, root;
    bool square=false;
};
struct Check {
    long long variable=0, constant=0;
    vector<tuple<int,int,int,int>> exceptions;
};

Check scan(int m, const vector<int>& ps, int required_ns=0) {
    const int chunks=(m+63)/64;
    vector<vector<Masks>> tables;
    for(int p:ps) {
        vector<vector<int>> counts(p,vector<int>(p));
        for(int a=1;a<p;a++) for(int b=1;b<p;b++)
            counts[a*b%p][(a+b)*((p+1)/2)%p]++;
        vector<Masks> table(p);
        for(int n=1;n<p;n++) {
            auto& t=table[n];
            t.keep.resize(chunks);
            t.root.resize(chunks);
            for(int x=0;x<m;x++) {
                int v=counts[n][x%p];
                if(v) t.keep[x/64]|=Bits(1)<<(x%64);
                if(v==1) t.root[x/64]|=Bits(1)<<(x%64);
            }
            t.square=count(counts[n].begin(),counts[n].end(),1)==2;
        }
        tables.push_back(move(table));
    }

    Check result;
    vector<unsigned char> word(m);
    vector<int> prefix(m);
    for(int n=1;n<m;n++) {
        if(gcd(n,m)>1) continue;
        int ns=1;
        array<const Masks*,6> masks{};
        for(int j=0;j<int(ps.size());j++) {
            masks[j]=&tables[j][n%ps[j]];
            if(!masks[j]->square) ns*=ps[j];
        }
        if(required_ns && ns!=required_ns) continue;
        int length=0;
        for(int block=0;block<chunks;block++) {
            Bits live=~Bits(0), low=0, mid=0, high=0;
            // Count local weights of one at each point with a three-bit counter.
            for(int j=0;j<int(ps.size());j++) {
                live &= masks[j]->keep[block];
                Bits v=masks[j]->root[block], carry=low&v;
                high ^= mid&carry;
                mid ^= carry;
                low ^= v;
            }
            while(live) {
                int i=__builtin_ctzll(live);
                word[length++]=((low>>i)&1)+2*((mid>>i)&1)+4*((high>>i)&1);
                live &= live-1;
            }
        }
        // The counter is a one-to-one encoding of surviving weights.
        for(int i=1;i<length;i++) {
            int j=prefix[i-1];
            while(j>0 && word[i]!=word[j]) j=prefix[j-1];
            prefix[i]=j+(word[i]==word[j]);
        }
        int d=length-prefix[length-1];
        if(length%d) d=length;
        if(d==1) result.constant++;
        else {
            result.variable++;
            if(d<length) result.exceptions.emplace_back(ns,n,length,d);
        }
    }
    return result;
}

#ifndef FIXED_STUDY
int main() {
#ifdef NDEBUG
#error Assertions must be enabled
#endif
    vector<int> primes={5,7,11,13,17,19,23,29,31,37,41,43};
    vector<pair<int,vector<int>>> tests;
    for(int mask=1;mask<(1<<primes.size());mask++) {
        if(__builtin_popcount(mask)>5) continue;
        int m=1;
        vector<int> ps;
        for(int i=0;i<int(primes.size());i++) if((mask>>i)&1) {
            m*=primes[i];
            ps.push_back(primes[i]);
        }
        if(m<=(ps.size()==5 ? 160000:50000)) tests.emplace_back(m,ps);
        if(m<=15000 && ps.size()<=4) {
            ps.push_back(3);
            tests.emplace_back(3*m,ps);
        }
    }
    sort(tests.begin(), tests.end());
    vector<Check> results(tests.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=int(tests.size())-1;i>=0;i--)
        results[i]=scan(tests[i].first,tests[i].second);
    for(int i=0;i<int(tests.size());i++) {
        int m=tests[i].first;
        const auto& r=results[i];
        cout<<"M,"<<m<<','<<r.variable<<','<<r.constant<<'\n';
        for(auto [b,n,l,d]:r.exceptions)
            cout<<"E,"<<m<<','<<b<<','<<n<<','<<l<<','<<d<<'\n';
    }
}
#endif
