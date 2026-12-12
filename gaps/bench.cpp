// Reuse the published sliding scan and reflected run walk unchanged.
#define main previous_main
#include "../affine/histogram.cpp"
#undef main
#include <immintrin.h>
#include <cstring>

struct Group{
    int pos,base,shift;
    U select;
};
struct Entry{
    U counts;
    int change;
};

// End at the eighth potential change or a length cap. No more than
// seven changes can affect the starts inside the group.
template<bool variable>
Hist grouped(const Case& c){
    Cycles m(c);
    const int p=c.p,q=c.q,first=q+(1-p)/2,len=q/2+1;
    rotate(m.b.begin(),m.b.begin()+first%q,m.b.end());
    rotate(m.delta.begin(),m.delta.begin()+first%q,m.delta.end());
    Bits a(m.a,p,2*p+len+64),b(m.b,q,p);
    vector<U> words(p+max(p,len));
    for(int i=0;i<p+max(p,len);i++) words[i]=a.word(i);
    vector<Group> groups;
    vector<Entry> table;
    for(int t=0;t<len;){
        int k=0,low=0,end=t;
        U sel=0;
        int loc[8],sign[8];
        while(end<len && end-t<(variable?64:8) && k<8){
            if(m.delta[end]){
                sel|=U(1)<<(end-t);
                loc[k]=end-t;
                sign[k++]=m.delta[end];
            }
            end++;
        }
        for(int i=0;i<k;i++) low+=sign[i]<0 && loc[i]<end-t-1;
        groups.push_back({t,int(table.size()),low,sel});
        for(int code=0;code<(1<<k);code++){
            int x=low,last=0;
            U h=0;
            for(int i=0;i<k;i++) if(code>>i&1){
                assert(0<=x && x<8);
                h+=U(loc[i]+1-last)<<(x*8);
                last=loc[i]+1;
                x+=sign[i];
            }
            if(last<end-t){
                assert(0<=x && x<8);
                h+=U(end-t-last)<<(x*8);
            }
            table.push_back({h,x-low});
        }
        t=end;
    }
    Hist total(p+1);
    #pragma omp parallel
    {
        int k=omp_get_thread_num(),n=omp_get_num_threads();
        int l=p*k/n,r=p*(k+1)/n;
        vector<int> current(r-l);
        Hist sums(p+1);
        int stride=p+24;
        vector<unsigned> bins(4*stride);
        for(int i=l;i<r;i++){
            int v=0;
            for(int j=0;j<p;j+=64) v+=__builtin_popcountll(words[i+j]&b.v[j/64]);
            current[i-l]=v;
            sums[v]--; // The column on the mirror is counted once.
        }
        auto flush=[&](){
            for(int j=0;j<4;j++) for(int x=0;x<=p;x++)
                sums[x]+=2*I(bins[j*stride+8+x]);
            fill(bins.begin(),bins.end(),0);
        };
        I pending=0;
        for(const auto& g:groups){
            if(pending+I(r-l)*64>UINT32_MAX){ flush(); pending=0; }
            pending+=I(r-l)*64;
            const U* data=words.data()+l+g.pos;
            const Entry* base=table.data()+g.base;
            for(int i=0;i<r-l;i++){
                const auto& e=base[_pext_u64(data[i],g.select)];
                int v=current[i];
                current[i]=v+e.change;
                auto* dest=reinterpret_cast<__m256i*>(bins.data()+(i%4)*stride+8+v-g.shift);
                auto add=_mm256_cvtepu8_epi32(_mm_cvtsi64_si128(e.counts));
                _mm256_storeu_si256(dest,_mm256_add_epi32(_mm256_loadu_si256(dest),add));
            }
        }
        flush();
        #pragma omp critical
        for(int x=0;x<=p;x++) total[x]+=sums[x];
    }
    return total;
}

int main(int argc,char** argv){
    assert(argc>=2);
    ofstream out(argv[1]);
    out<<"id,count,frequency\n";
    cout<<"id,rep,slot,method,seconds\n";
    Case c;
    const char* names[]={"runs","eight","jumps"};
    while(cin>>c.id>>c.e>>c.p>>c.q>>c.kind>>c.n>>c.low>>c.high){
        auto ref=histogram<0>(c);
        for(int rep=0;rep<(argc>2?1:3);rep++) for(int slot=0;slot<3;slot++){
            int method=(c.id+rep+slot)%3;
            auto start=chrono::steady_clock::now();
            auto h=method==0?histogram<2>(c):method==1?grouped<false>(c):grouped<true>(c);
            double seconds=chrono::duration<double>(chrono::steady_clock::now()-start).count();
            assert(h==ref);
            cout<<c.id<<','<<rep<<','<<slot<<','<<names[method]<<','<<fixed<<setprecision(9)<<seconds<<endl;
        }
        for(int x=0;x<=c.p;x++) if(ref[x]) out<<c.id<<','<<x<<','<<ref[x]<<'\n';
    }
    assert(out.good());
}
