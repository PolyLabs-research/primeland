#include "score.hpp"
#include "../tails/support.hpp"
#include <chrono>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <random>

#include "verify.hpp"

using Clock=chrono::steady_clock;
using Seconds=chrono::duration<double>;
void measure(const Case& c){
    for(int round=0;round<3;round++) for(int j=0;j<6;j++){
        Rule method=Rule((j+round*2+c.id)%6);
        auto start=Clock::now();
        Counts hits;
        auto split=start;
        {
            Cycles masks(c);
            if(method==Full) hits=full_scan(c,masks);
            else {
                auto sums=scores(c,masks,method);
                auto runs=select_runs(c,method,sums);
                split=Clock::now();
                hits=check_runs(c,masks,method,runs);
            }
        }
        auto end=Clock::now();
        cout<<c.id<<','<<round<<','<<method<<','<<hits[0]<<','<<hits[1]<<','
            <<fixed<<setprecision(7)<<Seconds(split-start).count()<<','<<Seconds(end-start).count()<<endl;
    }
}

// Validate the order directly by cross multiplication, including the tie
// at the last (possibly partial) group. No transform or scaled key here.
void validate_order(const Case& c,Rule rule,const Selected& runs,const vector<int>& value){
    int B=blocks(rule);
    auto width=[&](int i){
        return rule==Longer||rule==Centre?1:(i%B+1)*c.q/B-i%B*c.q/B;
    };
    for(int side:{0,1}){
        vector<bool> in(value.size());
        auto before=[&](int i,int j){
            I diff=I(value[i])*width(j)-I(value[j])*width(i);
            return diff==0?i<j:(side?diff>0:diff<0);
        };
        int last=-1;
        I size=0;
        for(auto run:runs[side]){
            if(rule==Longer){
                for(int y=run.l;y<run.r;y++){
                    assert(!in[y]);
                    in[y]=true;
                    if(last<0||before(last,y)) last=y;
                    size+=c.p;
                }
            }else{
                int j=(run.l*B+c.q-1)/c.q,i=run.t*B+j;
                assert(j*c.q/B==run.l && !in[i] && (last<0||before(last,i)));
                size+=run.r-run.l;
                assert(run.r<=(j+1)*c.q/B && (size==c.budget()||run.r==(j+1)*c.q/B));
                last=i; in[i]=true;
            }
        }
        assert(size==c.budget());
        for(int i=0;i<int(value.size());i++) if(!in[i]) assert(before(last,i));
    }
}

// Fisher-Yates with explicit rejection for repeatable permutations.
void permute(vector<int>& mask,mt19937_64& gen){
    for(U i=mask.size();i>1;i--){
        U x;
        do { x=gen(); } while(x < (-i)%i);
        swap(mask[i-1],mask[x%i]);
    }
}

string census(const Case& c,int trial){
    int p=c.p,q=c.q;
    Cycles masks(c);
    U seed=266415197046ULL+3*c.id+trial;
    if(trial>=0){
        mt19937_64 gen(seed);
        masks.a.resize(p);
        permute(masks.a,gen);
        permute(masks.b,gen);
        masks.a.resize(p+q);
        for(int i=p;i<p+q;i++) masks.a[i]=masks.a[i%p];
        for(int y=0;y<q;y++) masks.delta[y]=masks.b[(y+p)%q]-masks.b[y];
    }
    array<vector<int>,5> values;
    array<Selected,5> picks;
    array<Counts,5> reported;
    // Finish all scoring and selection before evaluating the reference.
    for(Rule rule:{Longer,Eight,Both,Shift,Centre}){
        values[rule]=scores(c,masks,rule);
        picks[rule]=select_runs(c,rule,values[rule]);
        validate_order(c,rule,picks[rule],values[rule]);
    }
    for(Rule rule:{Longer,Eight,Both,Shift,Centre})
        reported[rule]=check_runs(c,masks,rule,picks[rule]);

    // Independent masks from enumerating ordered products. Check the
    // selected counts again while visiting all pq starts in order.
    auto a=support(p,c.n),b=support(q,c.n);
    if(trial>=0){
        mt19937_64 gen(seed);
        permute(a,gen);
        permute(b,gen);
    }
    for(int i=0;i<p;i++) assert(a[i]==masks.a[i]);
    assert(b==masks.b);
    vector<int> delta(q);
    int count=0;
    for(int i=0;i<p;i++) count+=a[i]*b[i];
    int first=count;
    I qsum=0;
    for(int y=0;y<q;y++){
        delta[y]=b[(y+p)%q]-b[y];
        if(y) assert(values[Longer][y]==values[Longer][y-1]+delta[y-1]);
        qsum+=values[Longer][y];
        a.push_back(a[y%p]);
    }
    assert(qsum==I(p)*accumulate(b.begin(),b.end(),0));
    int shift=0;
    while(I(shift)*q%p!=p/2) ++shift;
    vector<array<int,2>> events(q);
    for(int side:{0,1}) for(int k=1;k<=4;k++)
        sort(picks[k][side].begin(),picks[k][side].end(),[](Run u,Run v){
            return u.t==v.t?u.l<v.l:u.t<v.t;
        });
    Counts total{};
    array<Counts,5> direct{},next{};
    I all=0;
    // For each row, read all starts once. Retain cumulative event counts
    // only at group boundaries and within the current row.
    vector<array<int,2>> prefix(q+1);
    for(int t=0;t<p;t++){
        int d=I(t)*q%p;
        int wide=0;
        for(int j=0;j<32;j++){
            int l=j*q/32,r=(j+1)*q/32,mid=(l+r-1)/2,sum=0;
            for(int y=l;y<r;y++){
                if(y==mid) assert(count==values[Centre][32*t+j]);
                int lo=count<=c.low,hi=count>=c.high;
                if(lo) events[y][0]++;
                if(hi) events[y][1]++;
                prefix[y+1]={prefix[y][0]+lo,prefix[y][1]+hi};
                sum+=count;
                count+=a[d+y]*delta[y];
            }
            assert(sum==values[Both][32*t+j]);
            assert(sum==values[Shift][32*((t+p-shift)%p)+j]);
            wide+=sum;
            if(j%4==3){
                assert(wide==values[Eight][8*t+j/4]);
                all+=wide;
                wide=0;
            }
        }
        for(int side:{0,1}){
            total[side]+=prefix[q][side];
            for(int k=1;k<=4;k++){
                auto& runs=picks[k][side];
                auto& i=next[k][side];
                while(i<I(runs.size())&&runs[i].t==t){
                    Run run=runs[i++];
                    direct[k][side]+=prefix[run.r][side]-prefix[run.l][side];
                }
            }
        }
    }
    for(int side:{0,1}) for(auto run:picks[Longer][side])
        for(int y=run.l;y<run.r;y++) direct[Longer][side]+=events[y][side];
    assert(count==first && direct==reported);
    assert(all==I(p)*accumulate(a.begin(),a.begin()+p,0)*accumulate(b.begin(),b.end(),0));
    ostringstream out;
    if(trial>=0) out<<trial<<','<<seed<<',';
    out<<c.id<<','<<I(p)*q<<','<<c.budget()<<','<<total[0]<<','<<total[1];
    for(auto hits:direct) out<<','<<hits[0]<<','<<hits[1];
    return out.str();
}

int main(int argc,char** argv){
    bool timing=argc==2 && string(argv[1])=="--time";
    bool control=argc==2 && string(argv[1])=="--shuffle";
    assert(argc==1||timing||control);
    vector<Case> cases;
    Case c;
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        assert(100<c.p && c.p<c.q && c.q<1000000 && gcd(c.p,c.q)==1);
        if(control){
            if(c.e==8) for(int j=0;j<3;j++) cases.push_back(c);
        }else if(!timing) cases.push_back(c);
        else if(c.id%24<3) measure(c);
    }
    if(timing) return 0;
    vector<string> results(cases.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<int(cases.size());i++) results[i]=census(cases[i],control?i%3:-1);
    for(auto& row:results) cout<<row<<'\n';
}
