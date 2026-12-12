// Extra diagnostics on the same exact 16-position tables.
#define main patterns_main
#include "patterns.cpp"
#undef main

int main(){
    cout<<"id,p,q,N,forced_starts,repeated_1_to_7,independent_repeats,expected_longer\n";
    Case c;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        Cycles m(c);
        m.a.resize(c.p);
        for(int& z:m.delta) z=abs(z);
        auto h=combine(m.a,m.delta);
        I forced=0,eq=0,n=I(c.p)*c.q;
        for(int k=0;k<Half;k++) if(!h[k] || !h[k+Half]) forced+=h[k]+h[k+Half];
        for(int d=1;d<=7;d++){
            int key=1+(1<<d)+(1<<(2*d));
            for(int k=key;k<Size;k+=1<<(2*d+1)) eq+=h[k];
        }
        I events=accumulate(h.begin()+Half,h.end(),I(0));
        double rate=double(events)/n,repeat=0;
        for(int d=1;d<=7;d++) repeat+=rate*rate*pow(1-rate,2*d-2);
        cout<<c.id<<','<<c.p<<','<<c.q<<','<<c.n<<','<<forced<<','<<eq<<','
            <<fixed<<setprecision(6)<<events*repeat<<','<<events*pow(1-rate,15)<<'\n';
    }
}
