#pragma once
#include "../alignment/verify.hpp"
#include <chrono>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <omp.h>

struct Answer {
    I clear,sparse,dense,whole=0;
};
template<class F> void run_panel(string method,F count){
    Case c;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        assert(c.p>1 && c.p<c.q && c.q<3000000 && gcd(c.p,c.q)==1);
        if(method=="scalar" && c.e>=11 && c.id%9!=3) continue;
        auto begin=chrono::steady_clock::now();
        auto result=count(c);
        auto elapsed=chrono::duration<double>(chrono::steady_clock::now()-begin).count();
        cout<<c.id<<','<<method<<','<<result.clear<<','<<result.sparse<<','<<result.dense<<','
            <<fixed<<setprecision(7)<<elapsed<<','<<result.whole<<endl;
    }
}
