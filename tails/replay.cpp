// Recheck every location by square histograms, raw cell occupancy and full sorting.
#include "../speed/period.hpp"
#include <string>
#include <iostream>
#include <sstream>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
struct Row{int id,e,p,q;string kind;I n;int low,high;};
string replay(Row row){
    int p=row.p,q=row.q;
    Local a(p,row.n),b(q,row.n);
    vector<unsigned char> raw(q+p),left(q+p+p),right(q+p);
    for(int i=0;i<int(left.size());i++) left[i]=a.w[i%p]>0;
    for(int i=0;i<int(right.size());i++) right[i]=b.w[i%q]>0;
    vector<int> rare(q),crowded(q);
    vector<I> sum(q);
    // q consecutive windows per block. Rebuild raw positions for each block.
    for(int block=0;block<p;block++){
        int offset=I(block)*q%p;
        for(int j=0;j<q+p;j++) raw[j]=left[offset+j]&right[j];
        int cur=accumulate(raw.begin(),raw.begin()+p,0);
        for(int j=0;j<q;j++){
            rare[j]+=cur<=row.low;
            crowded[j]+=cur>=row.high;
            sum[j]+=cur;
            cur+=raw[j+p]-raw[j];
        }
    }
    vector<int> prefix(q+p+1),order(q);
    for(int j=0;j<q+p;j++) prefix[j+1]=prefix[j]+right[j];
    auto available=[&](int i){return prefix[i+p]-prefix[i];};
    for(int j=0;j<q;j++) assert(sum[j]==I(a.count)*available(j));
    ostringstream out;
    out<<row.id;
    for(auto v:{&rare,&crowded}){
        iota(order.begin(),order.end(),0);
        stable_sort(order.begin(),order.end(),[&](int x,int y){
            return v==&rare?available(x)<available(y):available(x)>available(y);
        });
        I got=0;
        for(int t=0;t<q/100;t++) got+=(*v)[order[t]];
        out<<' '<<accumulate(v->begin(),v->end(),I(0))<<' '<<got;
    }
    out<<'\n';
    return out.str();
}
int main(){
    Row row;
    vector<Row> rows;
    while(cin>>row.id>>row.e>>row.p>>row.q>>row.kind>>row.n>>row.low>>row.high) rows.push_back(row);
    assert(cin.eof() && rows.size()==72);
    vector<string> result(rows.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=int(rows.size())-1;i>=0;i--) result[i]=replay(rows[i]);
    for(auto& line:result) cout<<line;
}
