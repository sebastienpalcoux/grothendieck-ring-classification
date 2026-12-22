// Two quarter masses at eight and sixty, integral row equations.
// C++17 with assertions, on the output of octmultihalfentry.
#define OCTMULTIHALFENTRY_INCLUDE
#include "octmultihalfentry.cc"

namespace quarter120 {
namespace quartersigned {
// A record determines the two entries of N up to one overall sign.
struct Pair {
    int r[2];
    Z lambda;
};
using EqPair=RowU<26>;

struct Obstruction {
    // Two scalar rows, two rows over Z[zeta_8]. Keep the two right
    // hand coefficients separate until the triangular reduction.
    Tri<26> sys{64};
    int n=0;
    explicit Obstruction(const Rows&t,const vector<int>& ix){
        vector<Pair> list;
        for(int j:ix){
            const Orbit&o=t.rows[j];
            int mask=required(o),start=__builtin_ctz(mask);
            Coset L(o.c,o.n);
            set<int> seen;
            for(int g=0;g<8;g++){
                int y=0;
                for(int l=1;l<8;l++)
                    if((mask>>l&1)&&sign(start^l,g)<0)y|=1<<l;
                if(!seen.insert(y).second)continue;
                int u=o.a*sign(2,g),v=o.b*sign(5,g);
                assert((u+v)%64==0&&(u-v)%64==0);
                list.push_back({{(u+v)/64,(u-v)/64},L.get(g,1)});
            }
            assert(int(seen.size())==o.size);
        }
        n=list.size();assert(n<=24);
        Mat c=t.S.C;for(auto&z:c)z=z.divide(11);
        Coset L(c,2);
        for(int a:{0,1}){
            EqPair sum{};
            for(int i=0;i<n;i++)sum[i]=list[i].r[a];
            sum[n+a]=4;sys.add(sum);
        }
        for(int a:{0,1}){
            Z z=L.get(a,1)*8;
            for(int g=0;g<8;g++)if(sign(7,g^a)>0)z=z-L.get(g,1);
            EqPair row[4]{};
            auto put=[&](int i,Z w){
                row[0][i]=w.a;row[1][i]=w.b;row[2][i]=w.c;row[3][i]=w.d;
            };
            for(int i=0;i<n;i++)put(i,list[i].lambda*list[i].r[a]);
            put(n+a,z);
            for(auto&w:row)sys.add(w);
        }
        for(int i=n;i<n+2;i++)for(auto&y:list){
            auto&b=sys.A[i];
            if((b[n]*y.r[0]+b[n+1]*y.r[1])&63){fails=true;return;}
        }
    }
    bool fails=false;
};

void signatures(const Basis&E){
    // A non-scalar sum on induction for the disjoint alternative.
    for(const auto& [z,k]:glob::op(E,255,2).zs){
        int c=glob::colour(z,2).code;
        assert(c==163||c==165);
        auto r=times2(times2(actratio(1,2),act(1,z),16),power(z,95,16),16);
        F v{};
        for(int g=0;g<8;g++)if(sign(7,g)>0)v=v+act(g,r);
        bool nonzero=false;
        for(int i=1;i<8;i++)if(v[i]%16)nonzero=true;
        assert(nonzero);
    }
    // The two possible masks for a common support of size two.
    for(int mask:{6,36})for(const auto& [z,k]:glob::op(E,mask,6).zs){
        int c=glob::colour(z,6).code;
        assert(c!=163&&c!=165);
    }
}
struct Counts{
    int total=0,lifts=0,all=0,six=0,two=0,disjoint=0;
    set<Basis> lat;
};
struct Trial:Fit{
    Counts& c;
    Trial(const Rows&t,Counts& c):Fit(t),c(c){lim=2000000;}
    void save(const Node&a)override{
        ++c.all;
        Obstruction f(t,a.ix);
        if(f.fails)return;
        int overlap=0;
        for(int i:a.ix){
            auto&z=t.rows[i];
            assert((!z.a||z.a==64)&&(!z.b||z.b==64));
            if(z.a&&z.b)overlap+=z.size;
        }
        if(overlap==0){++c.disjoint;return;}
        if(overlap==6){++c.six;return;}
        assert(overlap==2);++c.two;
        vector<pair<int,int>> masks;
        for(int i:a.ix)if(t.rows[i].a){
            auto&z=t.rows[i];
            assert(z.n==6&&z.size==2);
            masks.emplace_back(z.b,required(z));
        }
        sort(masks.begin(),masks.end());
        assert((masks==vector<pair<int,int>>{{0,6},{0,36},{64,36}}));
    }
};
void run(istream&in){
    prepare();six120::C.init();
    const auto orders=basefour::orders(5,2);
    Vac v(32,Basis{},Gram(32,Basis{},{}),3);
    Entry r;Counts c;
    map<int,G23> reduced;
    while(r.read(in)){
        ++c.total;
        if(r.u[26]||r.u[48]||r.u[50]||r.u[52]||r.u[46]!=16384)continue;
        ++c.lifts;
        assert(r.u[25]==0&&r.u[27]==16384);
        if(c.lat.insert(r.E).second)signatures(r.E);
        auto i=reduced.find(r.id);
        if(i==reduced.end())i=reduced.emplace(r.id,common(orders.at(r.id))).first;
        Stable S(r.u,2,v);
        FSpace H(5,S);assert(H.lambda()&&H.gamma());
        Rows t(r.u,S,H,i->second,r.E);
        assert(t.div==14&&t.calls<=t.L);
        Trial f(t,c);f.run();assert(f.work<=f.lim);
    }
    assert(in.eof());
    cout<<"Lifts "<<c.total<<" "<<c.lifts<<" "<<c.lat.size()<<endl;
    cout<<"Rows "<<c.all<<" "<<c.six<<" "<<c.two<<" "<<c.disjoint<<endl;
}
}
}
#ifndef OCTMULTIQUARTERSIGNED_INCLUDE
int main(int argc,char**argv){
    assert(argc==2);ifstream in(argv[1]);assert(in);
    quarter120::quartersigned::run(in);
}
#endif
