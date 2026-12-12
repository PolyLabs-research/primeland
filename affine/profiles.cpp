// A certificate for each longer cycle, using exact 64-bit words.
#include "../tails/support.hpp"
#include <algorithm>
#include <iostream>
#include <string>
using namespace std;
using I=int64_t;

int main(){
    int id,e,p,q,l,u;
    I n;
    string kind;
    cout<<"id,p,q,N,starts,allowed_p,cut_columns,distinct_words,profiles,profile_entries,constant_runs,run_representatives\n";
    while(cin>>id>>e>>p>>q>>kind>>n>>l>>u){
        auto a=support(p,n),b=support(q,n);
        I allowed=count(a.begin(),a.end(),1),cuts=0;
        assert(p>=128 && p<q && allowed==(p+(kind[0]=='S'?1:-1))/2);
        vector<uint64_t> words(q);
        uint64_t bits=0;
        for(int j=0;j<q+63;j++){
            bits=(bits<<1)|b[j%q];
            if(j>=63) words[j-63]=bits;
        }
        sort(words.begin(),words.end());
        I distinct=unique(words.begin(),words.end())-words.begin();
        for(int j=0;j<q;j++) cuts+=b[j]!=b[(j+p)%q];
        assert(cuts && cuts%2==0);
        cout<<id<<','<<p<<','<<q<<','<<n<<','<<I(p)*q<<','<<allowed<<','<<cuts<<','<<distinct;
        if(distinct==q) cout<<','<<cuts/2+1<<','<<cuts/2*p+1;
        else cout<<",,";
        cout<<','<<allowed*cuts<<','<<allowed*cuts/2+1<<'\n';
    }
}
