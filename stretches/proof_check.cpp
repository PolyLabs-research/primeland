// Exhaust every possible order and every activation of at most ten
// changes, with inert positions interleaved. Verify the sharp extremes.
#include "endpoint.hpp"

int main(){
    Case c{0,10,2111,4099,"SS",1,471,579};
    Cycles m(c);
    I trials=0;
    for(int n=0;n<=10;n++) for(int order=0;order<(1<<n);order++){
        fill(m.delta.begin(),m.delta.end(),0);
        U rise[8]={},fall[8]={};
        for(int i=0;i<n;i++){
            int j=i*49+7;
            bool up=order>>i&1;
            m.delta[j]=up?1:-1;
            (up?rise:fall)[j/64]|=U(1)<<(j%64);
        }
        PrefixMap table;
        table.build(m,512,512);
        assert(int(table.limits.size())==n+1);
        vector<int> maxima(n+1,-1000),minima(n+1,1000);
        for(int bits=0;bits<(1<<n);bits++){
            U mask[8]={};
            int x=0,low=0,high=0;
            for(int i=0;i<n;i++){
                int j=i*49+7;
                if(bits>>i&1){
                    mask[j/64]|=U(1)<<(j%64);
                    x+=m.delta[j];
                }
                low=min(low,x);
                high=max(high,x);
            }
            int h=agreements<512>(reinterpret_cast<const unsigned char*>(mask),rise,fall);
            assert(0<=h && h<=n && x==h-table.entries[0].falls);
            minima[h]=min(minima[h],low);
            maxima[h]=max(maxima[h],high);
            trials++;
        }
        int f[11]={};
        for(int j=0;j<n;j++) f[j+1]=f[j]+((order>>j&1)==0);
        auto g=gate(c,f,n);
        for(int h=0;h<=n;h++){
            int change=h-g.falls;
            assert(min(0,change)-(g.lower-c.low)<=minima[h]);
            assert(max(0,change)+(c.high-g.upper)>=maxima[h]);
            unsigned word=table.limits[h];
            assert(-int(word&65535)==minima[h] && int(word>>16)==maxima[h]);
        }
    }
    cout<<trials<<" sign and activation cases verified"<<endl;
}
