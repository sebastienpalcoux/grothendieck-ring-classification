// A regular orbit and the cost of the pair at fifteen.
#define OCT60_CONTACTPAIR_EXTRA
#include "oct60contactpair.cc"

namespace fullorbit1791{
using namespace gg;
namespace ts=twosupport1791;
using Phases=span1791::Phases;
void exclude(const Basis&A,const wjoint::Vacuum&v){
    for(auto&q:v.q)
        assert(!gain::div(q+expand(q,G[1])-expand(q,G[4])-expand(q,G[5]),32));
    Basis B=gain::sum_order(A);
    vector<F> L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    set<int> classes;
    auto visit=[&](auto&&self,int i,F a)->void{
        if(i<8){
            for(int j=0;j<16;j+=D[i][i],a=a+D[i])self(self,i+1,a);
            return;
        }
        a=gain::reduce(a,16);
        if(residue(a)!=one||ts::projective(a,16)!=a||rem(pairing(a,one),32))return;
        for(auto c:ts::classes16(a)){
            classes.insert(c.code);
            if(c.code==504||c.code==505||c.code==510)
                assert(!gain::div(a+expand(a,G[5]),8));
        }
    };
    visit(visit,0,{});
    assert((classes==set<int>{120,126,127,128,129,134,135,256,257,262,263,504,505,510}));
}
using R=ts::R;
bool full(const R&c){
    for(int j=0;j<4;j++)
        if(abs(c[2*j])!=4||c[2*j]!=-c[(2*j+4)%8])return false;
    return true;
}
void test(const Basis&H,const Regular&w,Phases&p){
    auto rows=ynorm1791::list(H,p[0]);
    for(auto&x:rows){
        if(x.o->cost[1])continue;
        if(x.t==0&&x.n==4)continue;
        assert(x.n==8);
        if(full(x.c)){
            assert((8/x.k)*x.o->cost[0]==p[0].cost[0]);
            continue;
        }
        bool bad=false;
        for(int j=0;j<4;j++)if(!x.c[2*j]&&(x.c[2*j+1]&1)&&(x.r[j]&1)){
            auto a=w.a[0][2*j];assert(a.a==4&&(a.b&1));bad=true;
        }
        assert(bad);
    }
}
template<class Action>void run(Action action){
    int total=0,cut=0;set<int> orders;
    const energy1791::Key triple={32,32,24,24,24,0,0,32,32,-16,-16,-16};
    contactpair1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==triple&&j==61){
            for(int k=2;k<5;k++)assert(!z[V+k]);
            if(!cut)exclude(H,v);
            assert(fiveorbit1791::classes5(e.w,p,true)==16);
            test(H,e.w,p);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Full orbit "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==6&&total==160&&orders.size()==9);
}
}
#ifndef OCT60_FULLORBIT_EXTRA
int main(){wide::init();energy1791::read();fullorbit1791::run([](auto&&...){});}
#endif
