#include "fold.hpp"
#include <random>
using Clock=chrono::steady_clock;
constexpr const char* labels[]={"fixed","selector","fold","two","four","map2","map4"};
template<int W> Totals evaluate(const Case& c,int which){
    Cycles m(c);
    switch(which){
        case 2: return folded<W,1,false>(c,m);
        case 3: return folded<W,2,false>(c,m);
        case 4: return folded<W,4,false>(c,m);
        case 5: return folded<W,2,true>(c,m);
        case 6: return folded<W,4,true>(c,m);
    }
    int w=which?widths[choose(c.p,c.q,estimate(c,m,true))]:W;
    auto z=execute(c,m,w);
    return {z.sparse,z.dense,0,z.split,z.individual};
}
int main(){
    mt19937 rng(1819514352);
    Case c;
    cout<<"id,rep,order,method,sparse,dense,bypass,refine,individual,seconds"<<endl;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        array<int,7> seq={0,1,2,3,4,5,6};
        shuffle(seq.begin(),seq.end(),rng);
        Totals ref;
        for(int rep=0;rep<3;rep++){
            if(rep==1) reverse(seq.begin(),seq.end());
            if(rep==2) shuffle(seq.begin(),seq.end(),rng);
            for(int i=0;i<7;i++){
                int k=seq[i];
                auto t=Clock::now();
                Totals z=(c.e==10?evaluate<512>(c,k):evaluate<1024>(c,k));
                double sec=chrono::duration<double>(Clock::now()-t).count();
                if(!rep&&!i) ref=z;
                assert(z.sparse==ref.sparse && z.dense==ref.dense);
                cout<<c.id<<','<<rep<<','<<i<<','<<labels[k]<<','<<z.sparse<<','<<z.dense<<','
                    <<z.bypass<<','<<z.refine<<','<<z.individual<<','<<fixed<<setprecision(9)<<sec<<endl;
            }
        }
    }
}
