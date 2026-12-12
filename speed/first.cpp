// First difference between halves using rare weight ranks only.
// Check against the two-ended survivor stream, including actual half-turns.
#include "period.hpp"
#include <iostream>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
int main(){
    string shape,kind;
    int e,p,q,id=0;
    I n;
    while(cin>>shape>>e>>p>>q>>kind>>n){
        Problem s(I(p)*q,n);
        int calls=0;
        I first=-2;
        if(s.limit && s.limit%2==0){
            Rank rank(s);
            auto a=positions(s,0),b=positions(s,1);
            vector<I> points;
            merge(a.begin(),a.end(),b.begin(),b.end(),back_inserter(points));
            auto type=[&](I x){return s.a.w[x%p]*s.b.w[x%q];};
            I mid=points.size()/2;
            first=-1;
            for(I i=0;i<mid;i++){
                I x=points[i],y=points[i+mid];
                I j=rank(x),k=rank(y)-s.length/2;
                calls+=2;
                if(j!=k || type(x)!=type(y)){
                    first=min(j,k);
                    break;
                }
            }
            assert(first==mirror(s));
        }
        cout<<id++<<' '<<first<<' '<<calls<<'\n';
    }
}
