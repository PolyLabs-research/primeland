// Exhaust every activation for synthetic groups, including full 64-step spans.
#include "narrow.hpp"

static void check_tables(){
    Entry entries[256];
    long checked=0;
    for(int k=0;k<=8;k++) for(int s=0;s<(1<<k);s++){
        for(int gap:{1,8}){
            vector<int> changes(64);
            for(int j=0;j<k;j++) changes[(j+1)*gap-1]=s>>j&1?1:-1;
            for(auto t:partition_edges(changes,64)){
                build_tile(t,changes.data(),entries);
                int count=__builtin_popcountll(t.select);
                for(int code=0;code<(1<<count);code++){
                    int displacement=0,bit=0;
                    U hist=0;
                    for(int j=t.pos;j<t.stop;j++){
                        int offset=displacement+t.low;
                        assert(offset>=0 && offset<8);
                        hist+=U(1)<<(offset*8);
                        if(changes[j] && (code>>bit++&1)) displacement+=changes[j];
                    }
                    assert(entries[code].counts==hist && entries[code].change==displacement);
                    checked++;
                }
            }
        }
    }
    cout<<checked<<" synthetic activations passed\n";
}

int main(){
    check_tables();
    int tested=0;
    Case c;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        auto ref=histogram<0>(c);
        assert(grouped<true>(c)==ref);
        for(int groups:{1,3,16,64,256,1024}){
            assert(batched(c,groups)==ref);
            assert(narrow(c,groups)==ref);
        }
        assert(batched(c,0)==ref);
        tested++;
    }
    cout<<tested<<" grids passed\n";
}
