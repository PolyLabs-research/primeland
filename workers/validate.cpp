#include "independent.hpp"

// Exhaust sign orders and activation codes, with and without trailing zeros.
static void check_buildup(){
    alignas(64) Entry entries[256];
    long checked=0;
    for(int k=0;k<=8;k++) for(int signs=0;signs<(1<<k);signs++){
        for(int gap:{1,3,8}){
            vector<int> delta(64);
            for(int i=0;i<k;i++) delta[(i+1)*gap-1]=signs>>i&1?1:-1;
            for(auto g:partition_edges(delta,64)){
                extend_table(g,delta.data(),entries);
                int bits=__builtin_popcountll(g.select);
                for(int code=0;code<(1<<bits);code++){
                    int x=0,bit=0;
                    U packed=0;
                    for(int j=g.pos;j<g.stop;j++){
                        assert(0<=g.low+x && g.low+x<8);
                        packed+=U(1)<<(8*(g.low+x));
                        if(delta[j] && (code>>bit++&1)) x+=delta[j];
                    }
                    assert(entries[code].counts==packed && entries[code].change==x);
                    checked++;
                }
            }
        }
    }
    cout<<checked<<" direct activation checks passed\n";
}

static void check_storage(){
    LocalTotals loc;
    Hist mirror(4099),test(4099);
    for(auto i:{2000,0,3000,4098,1500}){
        int hi=min(4098,i+511);
        auto data=loc.cover(i,hi);
        for(int x=i;x<=hi;x++){
            I increment=I(x-2000)*1000000000;
            data[x-i]+=increment;
            mirror[x]+=increment;
        }
    }
    loc.merge(test);
    assert(test==mirror);
}

int main(){
    check_storage();
    check_buildup();
    int tested=0;
    Case c;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        Hist ref=histogram<0>(c);
        assert(batched(c,256)==ref);
        assert(narrow(c,256)==ref);
        for(int n:{1,5}){
            omp_set_num_threads(n);
            assert(independent<Mode::Late>(c)==ref);
            assert(independent<Mode::Fast>(c)==ref);
            for(int chunk:{0,3,127,1024,2048,4096,8192})
                assert(independent<Mode::Private>(c,chunk)==ref);
        }
        tested++;
    }
    cout<<tested<<" grids checked with one and five workers\n";
}
