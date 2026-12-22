// At high angular weight the support of U2 is integral and an
// action at five forces a restriction on its local denominator.
// C++17 with assertions. Input: split projections, records and flags
// from octmultipairtrace. Output: only the retained lifts at (2,3).
#define OCTMULTIPAIRTWOSHIFT_INCLUDE
#include "octmultipairtwoshift.cc"
namespace pairhigh120{
using namespace twoshift120;
using Profile=array<int,4>;
using Options=map<F,map<Indices,PlanMix>>;

bool strong(const LowRecord&r){
   return r.p[8]!=-14*2048||r.p[9]!=32*2048;
}

bool move(const F&w){
    auto C=local_row(w);
    for(int h:{1,2,4}){
        auto f=C[h].divide(1)*C[0].divide(1).inv();
        auto g=C[h^4].divide(1)*C[4].divide(1).inv();
        if(!(f-g).div(8))return true;
    }
    return false;
}
struct Solver{
    Clip c;
    Universal U0;
    map<int,Global>I,J;
    map<F,Grid>T;
    map<int,Engine>C;
    Options used;
    int single=0,both=0,shorter=0;
    set<F> seen;
    const vector<Basis>&O;
    explicit Solver(const vector<Basis>&O):O(O){}
    template<typename Fn>
    bool solve(const LowRecord&r,const Signed&a,Fn fn){
        int e=c.tighten(r,a,other_label(3));F y{a.pos,e};
        auto&G=T.try_emplace(y,3,r,O.at(r.id),c.E[e]).first->second;
        auto K=matrix(r,a);
        auto&A=I.try_emplace(e,2,3,c.E[e],U0).first->second;
        auto&B=J.try_emplace(e,3,2,c.E[e],U0).first->second;
        auto key=Indices(G,K,a);
        auto it=used[y].find(key);
        if(it==used[y].end()){
            pairwhole120::Joint P(G,K,a,A,B);
            it=used[y].try_emplace(key,P.I,a.xy[G.k],P.left,K).first;
        }
        auto&Q=C.try_emplace(e,2,3,A).first->second;
        auto x=column(r,a);
        liftpair120::Table R(G.system(K),K,2,3,r,a);
        bool keep=false;
        for(auto&[p,q]:it->second.opts){
            if(!Q.possible(p,q,Q.list({{},x})))continue;
            if(!R.match(p,q,[](const auto&,const auto&){return true;}))continue;
            assert(p.size()==1&&q.size()<=1);
            const auto&[t,w]=p[0];
            auto [s,m,n,u,v]=t;
            assert(u==1&&!v);
            if(n==4){
                assert(s==4&&(m&255)==60&&q.size()==1);
                assert(q[0].first==t&&abs(w[2])==16&&q[0].second[2]==-w[2]);
                assert(move(w));seen.insert(w);++shorter;
                continue;
            }
            assert(n==8);
            if(q.empty()){assert(s==8&&(m&255)==254);++single;}
            else{
                assert(s==4&&(m&255)==150);
                assert(q[0]==p[0]);++both;
            }
            F ref{0,0,0,0,0,-32,-8};
            assert(w==ref);
            // The eight-position option has vanishing z_8 throughout.
            assert(!R.match(p,q,[](const auto&a,const auto&b){
                return (a.a&&a.a->z[2])||(b.a&&b.a->z[2]);
            }));
            if(fn(G,K,Q,R,p,q,x))keep=true;
        }
        return keep;
    }
};
void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream src(argv[2],ios::binary),bits(argv[3],ios::binary);
    ofstream out(argv[4],ios::binary),flags(argv[5],ios::binary);
    assert(src&&bits&&out&&flags);
    Signed a;Solver S(O);
    set<int>pos,orders;set<Basis>lattices;
    map<Profile,array<int,2>> cnt;
    int n=0,m=0;
    while(a.read(src)){
        assert(bits.get()==64);++n;
        auto&r=L.at(a.pos-1);
        if(pairmask(r)!=3)continue;
        Profile key{r.p[12]/2048,r.p[13]/2048,r.p[8]/2048,r.p[9]/2048};
        cnt[key][0]++;
        if(strong(r)&&!S.solve(r,a,[](auto&...){return true;}))continue;
        cnt[key][1]++;
        pos.insert(a.pos);orders.insert(r.id);lattices.insert(r.E);
        ++m;a.write(out);flags.put(char(64));
    }
    out.close();flags.close();
    assert(n==672&&src.eof()&&bits.get()==-1&&out&&flags);
    cout<<"Options "<<S.shorter<<" "<<S.seen.size()<<" "<<S.single<<" "<<S.both<<endl;
    for(auto&[p,t]:cnt)
        cout<<"Profile "<<p[0]<<" "<<p[1]<<" "<<p[2]<<" "<<p[3]<<" "<<t[0]<<" "<<t[1]<<endl;
    cout<<"Within pair "<<m<<" "<<pos.size()<<" "<<orders.size()<<" "<<lattices.size()<<endl;
}
}
#ifndef OCTMULTIPAIRHIGH_INCLUDE
int main(int argc,char**argv){assert(argc==6);pairhigh120::run(argv);}
#endif
