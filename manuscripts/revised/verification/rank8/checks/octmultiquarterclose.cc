// One group of eight, with signature chi_1, on the four quarter masses.
// C++17 with assertions. Inputs are the projections and frame and third records.
#define OCTMULTIQUARTERREAL_INCLUDE
#include "octmultiquarterreal.cc"
namespace quarterclose120 {
using namespace quarterlink120;
using quarterlink120::Input;
using quarterlink120::Hash;
using quarterlink120::Datum;
using quarterlink120::Piece;
using quarterlink120::Test;
using quarterlink120::Traits;
using quarterlink120::Low;
using quarterlink120::XList;
using quarterreal120::Cells;
using quarterzero120::Sum;
using Key=pair<int,Hash>;
using Counts=array<long long,6>;

// Physical indices 2,6,3,7 are array positions 0,1,2,3.
struct Row {
    Sum z;
    array<Piece,4> p{};
    int mask=0,signs=0,lead=0,zero=0,low=0,high=0;
    Row(const Datum&d,quarterreal120::Sig s,int m):mask(m),signs(s.pos),lead(s.l){
        Test y(d);
        for(int i=0;i<7;i++)z.xx[i]=d.s*d.x[i]*d.x[i];
        for(int i=0;i<4;i++)if(mask>>i&1)
            p[i]=quarterlink120::row(d,y,i+2);
        for(int g:y.G)for(int h:{g,g^2})
            quarterzero120::addvac(z.v,y.y,h,quarterlink120::weight(d,h)/2);
        zero=d.n==0;
        // Only disjoint small groups use these two counts.
        if(!zero&&!(d.mask&34)&&quarterreal120::col(local_row(d.x)[0],d.n)==1){
            if(d.n==4)low=d.s/2;
            if(d.n>=8)high=d.s/2;
        }
    }
};

struct Part {
    Sum z;
    int signs,lead;
    int zero,low,high;
    // A shared group at 6,7 must match the target at 7 as well.
    Piece other{};
    explicit Part(const Row&a):z(a.z),signs(a.signs),lead(a.lead),
        zero(a.zero),low(a.low),high(a.high),other(a.p[3]){}
    Part(const Row&a,const Row&b):z(a.z+b.z),signs(a.signs&b.signs),
        lead(a.lead|b.lead),zero(a.zero+b.zero),
        low(a.low+b.low),high(a.high+b.high){}
};

// A nonempty list specifies the options for a fixed group of eight.
// The key records n=0, numbers of low and high pairs, and the two
// alternatives used by the angular tests (last component as a bit set).
using Kind=array<int,4>;
using List=vector<Sum>;
using Bank=map<Kind,List>;
bool cover(const Kind&a,const Kind&b){
    return a[0]+b[0]||(a[1]+b[1]>=1&&a[2]+b[2]>=2);
}
struct Search {
    const Traits&t;
    Counts&counts;
    array<map<Key,vector<Part>>,5> M;
    vector<Row> regular;
    array<Hash,4> goal;
    Hash vacuum;
    bool weak;
    static Key key(const Piece&p){return {p.q,p.h};}
    Search(const Traits&t,Low v,Cells&W,Counts&cnt):t(t),counts(cnt),
        vacuum(quarterzero120::vacuum(t)),weak(!t.X[0]&&!t.Y[0]){
        for(int i=0;i<4;i++){goal[i]=target(t,i+2);v.vanish(9+i);}
        static const auto ms=masks();
        for(int i=0;i<4;i++){
            vector<Row>small;
            XList X(t,i+2);
            for(auto [m,s]:ms)if((m&16)&&(m>>label[i+2]&1))
                X.begin(v,m,s);
            for(auto&d:X.rows){
                if(first(d)!=i+2||d.n%4||!quarterzero120::ratios(d))continue;
                int m=0;bool ok=true;
                for(int j=0;j<4;j++){
                    int u=abs(d.t[j+2]);
                    if(d.s==8?u!=1:u&&u!=2)ok=false;
                    if(u)m|=1<<j;
                }
                if(!ok)continue;
                auto s=W.get(d);
                if(d.s==8){
                    if(!d.n||!(s.pos&2))continue;
                    regular.emplace_back(d,s,m);
                    continue;
                }
                if(!d.n)s.pos&=32;
                if(m&5)s.pos&=~32;
                if(d.s==2){
                    assert(m==(1<<i));
                    if(s.pos)small.emplace_back(d,s,m);
                    continue;
                }
                assert(d.s==4);
                if(m!=(1<<i)&&(m!=10||d.n))continue;
                for(int j=0;j<4;j++)if(m>>j&1)s.pos&=~(1<<label[j+2]);
                if(!s.pos)continue;
                Row b(d,s,m);
                M[m==10?4:i][key(b.p[i])].emplace_back(b);
            }
            for(int a=0;a<int(small.size());a++)for(int b=0;b<=a;b++){
                auto&x=small[a];auto&y=small[b];
                if(x.signs&y.signs)
                    M[i][key(x.p[i]+y.p[i])].emplace_back(x,y);
            }
        }
    }
    Key need(const Row&a,int i)const{
        return {8*t.X[i+2]-a.p[i].q,goal[i]-a.p[i].h};
    }
    void join(const Row&a,const Kind&p,const Kind&q,const Kind&r,const Kind&s,
              const List&L,const List&M,const List&N,const List&P){
        if(!cover(p,q)||!cover(r,s))return;
        int options=p[3]|r[3];
        if(!options||(q[0]&&!(options&2)))return;
        ++counts[3];
        map<Hash,vector<F>> H;
        for(auto&x:L)for(auto&y:M){
            auto z=a.z+x+y;
            if(z.bound(t))H[z.v].push_back(z.xx);
        }
        for(auto&x:N)for(auto&y:P){
            auto z=x+y;
            if(!(a.z+z).bound(t))continue;
            auto it=H.find(vacuum-z.v);
            if(it==H.end())continue;
            ++counts[4];
            for(auto&v:it->second)if((Sum{{},v}+z).bound(t)){
                ++counts[5];return;
            }
        }
    }
    void solve(){
        ++counts[0];counts[1]+=regular.size();
        List unit(1);
        for(auto&a:regular){
            Bank B[4];
            for(int i=0;i<4;i++){
                auto it=M[i].find(need(a,i));if(it==M[i].end())continue;
                for(auto&b:it->second){
                    int signs=b.signs;
                    if(i==0&&!(a.lead&2))signs&=b.lead;
                    if(!signs||!(a.z+b.z).bound(t))continue;
                    int options=0;
                    if(i==0||i==2){
                        if(weak&&(signs&2))options|=1;
                        if((signs&4)||(i==2&&(signs&8)))options|=2;
                    }
                    B[i][{b.zero,b.low,b.high,options}].push_back(b.z);
                }
            }
            if(B[0].empty()||B[2].empty())continue;
            ++counts[2];
            List shared;
            auto it=M[4].find(need(a,1));
            if(it!=M[4].end())for(auto&b:it->second){
                Key k=key(b.other),j=need(a,3);
                if(!(k<j)&&!(j<k)&&(a.z+b.z).bound(t))shared.push_back(b.z);
            }
            for(auto&[p,L]:B[0])for(auto&[r,N]:B[2]){
                if(!shared.empty())join(a,p,{1},r,{1},L,shared,N,unit);
                for(auto&[q,M]:B[1])for(auto&[s,P]:B[3])join(a,p,q,r,s,L,M,N,P);
            }
        }
    }
};
void run(const char*prefix,const char*frame,const char*third){
    Input A(prefix,frame,third);
    map<int,Cells> pool;
    Counts data[2]{};
    for(int j=0;j<int(A.A.size());j++){
        auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
        if(mass(r)[5]!=8)continue;
        int e=A.index(j,3);if(e<0)continue;
        auto u=A.system(e,j);if(exact(u,60)>=7)continue;
        Traits t(r,a,3);t.tighten(u);
        auto&W=pool.try_emplace(e,A.R.E.at(e)).first->second;
        Search s(t,u,W,data[!t.X[0]&&!t.Y[0]]);s.solve();
    }
    for(auto&c:data){
        cout<<"One";for(auto n:c)cout<<" "<<n;cout<<endl;
        assert(!c[5]);
    }
    assert(data[0][0]==3928&&data[1][0]==336&&pool.size()==11);
}
}
#ifndef OCTMULTIQUARTERCLOSE_INCLUDE
int main(int n,char**v){
    assert(n==4);
    quarterclose120::run(v[1],v[2],v[3]);
}
#endif
