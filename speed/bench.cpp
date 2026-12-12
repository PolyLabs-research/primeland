#include "period.hpp"
#include <iostream>
#include <string>
#include <chrono>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using Clock=chrono::steady_clock;
int main(int argc,char** argv){
    bool verify=argc>1 && string(argv[1])=="check";
    string shape,kind;
    int e,p,q,id=0;
    I n;
    while(cin>>shape>>e>>p>>q>>kind>>n){
        I h=I(p)*q;
        assert(gcd(h,n)==1 && p>=5 && p<q && q<2000000);
        bool large=e>9 && argc<3;
        int start=large?RANK:SCAN, methods=PAIRED-start+1;
        if(verify){
            Problem s(h,n);
            assert(s.p==p && s.q==q);
            I period=solve(h,n,RANK);
            for(int m=start;m<=PAIRED;m++) assert(solve(h,n,Method(m))==period);
            I first=-2;
            if(s.limit>0 && s.limit%2==0){
                first=mirror(s);
                assert((first==-1)==((s.length/period)%2==0));
                if(!large){
                    Lists ranks=direct(s);
                    I gap=s.length/2,bad=gap;
                    // Symmetric difference of the two halves of each class.
                    for(auto& list:ranks){
                        auto cut=lower_bound(list.begin(),list.end(),gap);
                        auto i=list.begin(),j=cut;
                        while(i!=cut && j!=list.end() && *i==*j-gap){++i;++j;}
                        if(i!=cut) bad=min(bad,*i);
                        if(j!=list.end()) bad=min(bad,*j-gap);
                    }
                    assert((bad==gap?-1:bad)==first);
                }
            }
            cout<<id<<' '<<s.length<<' '<<s.limit<<' '<<period<<' '<<first<<'\n';
        }else{
            I expected=-1;
            // Aim for measurable batches on small moduli and a single full
            // execution on larger ones. Use the same batch for every method.
            int repeats=max<I>(1,20000/(p+q));
            for(int r=-1;r<5;r++){
                for(int j=0;j<methods;j++){
                    int m=start+(id+r+1+j)%methods;
                    int count=r<0?1:repeats;
                    I total=0;
                    auto begin=Clock::now();
                    for(int i=0;i<count;i++){
                        I result=solve(h,n,Method(m));
                        asm volatile("" : : "g"(result) : "memory");
                        total+=result;
                    }
                    auto ns=chrono::duration_cast<chrono::nanoseconds>(Clock::now()-begin).count();
                    if(expected<0) expected=total;
                    assert(total==count*expected);
                    if(r>=0) cout<<id<<' '<<m<<' '<<r<<' '<<count<<' '<<ns<<' '<<expected<<'\n';
                }
            }
        }
        ++id;
    }
    assert(cin.eof());
}
