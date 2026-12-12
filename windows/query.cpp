// One window per invocation. Zero-based coordinates, cyclic and half-open.
#include "windows.hpp"
#include <charconv>
#include <iomanip>
#include <iostream>
#include <string>
#include <stdexcept>
bool prime(I x){
    if(x<2) return false;
    for(I i=2;i*i<=x;i++) if(x%i==0) return false;
    return true;
}
I integer(string text){
    I v=0;
    auto end=text.data()+text.size();
    auto result=from_chars(text.data(),end,v);
    if(result.ec!=errc() || result.ptr!=end || v<0 || v>1000000000000000LL)
        throw invalid_argument("Expected a nonnegative integer up to 10^15");
    return v;
}
int main(int argc,char** argv){
    if(argc!=6){
        cerr<<"Usage: query H N raw|rank start width\n";
        return 2;
    }
    try {
        I h=integer(argv[1]),n=integer(argv[2]),start=integer(argv[4]),k=integer(argv[5]);
        string mode=argv[3];
        if(mode!="rank" && mode!="raw") throw invalid_argument("Mode must be raw or rank");
        if(h<35 || h>4000000000000LL || h%2==0 || n<1 || n>=h || gcd(n,h)!=1)
            throw invalid_argument("Require odd H = pq and a coprime remainder 0 < N < H");
        I p=smaller(h);
        if(p<5 || h/p<=p || h/p>2000000 || !prime(h/p))
            throw invalid_argument("Require two primes 5 <= p < q <= 2000000");
        Problem s(h,n);
        Query w{mode=="rank",start,k};
        auto v=ask(Index(s),w);
        auto c=v.bins;
        cout<<"H "<<h<<"    L "<<s.length<<"    N "<<n<<"\n"
            <<mode<<" start "<<start<<"    width "<<k<<"\n";
        if(k) cout<<"Raw start "<<v.first<<"    last "<<(v.first+v.span-1)%h
                  <<"    span "<<v.span<<"\n";
        cout<<"Weight 0    "<<v.span-c.size()<<"\nWeight 1    "<<c.a<<"\nWeight 2    "<<c.b
            <<"\nWeight 4    "<<c.c<<"\nSurvivors   "<<c.size()<<"\nTotal mass  "<<c.mass()<<"\n"
            <<setprecision(12);
        if(v.span) cout<<"Survivor density "<<double(c.size())/v.span<<"\n";
        if(c.size()) cout<<"Mean positive weight "<<double(c.mass())/c.size()<<"\n";
    }catch(const invalid_argument& e){
        cerr<<e.what()<<'\n';
        return 2;
    }
}
