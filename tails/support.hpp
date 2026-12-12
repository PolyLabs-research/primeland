#pragma once
#include <cstdint>
#include <vector>
#include <cassert>
inline std::vector<int> support(int prime,int64_t n){
    std::vector<int> live(prime),inverse(prime);
    for(int u=1;u<prime;u++){
        int inv=u==1?1:prime-int64_t(prime/u)*inverse[prime%u]%prime;
        inverse[u]=inv;
        int64_t v=n%prime*inv%prime;
        assert(u*v%prime==n%prime);
        live[(u+v)*((prime+1)/2)%prime]=1;
    }
    return live;
}
