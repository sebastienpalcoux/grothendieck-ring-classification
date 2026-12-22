// Restriction of two orthogonal columns to a transitive orbit.
#define OCT60_FULLORBIT_EXTRA
#include "oct60fullorbit.cc"

namespace transitive1791{
using namespace gg;
using ynorm1791::Item;
using span1791::Phases;
bool bessel(const Item&x,const Shell&p){
    auto a=ynorm1791::parts(x.r);
    Vec<5> b={0,0,a[0]*a[0],a[2]*a[2]+a[3]*a[3],a[1]*a[1]};
    for(int j=2;j<5;j++)
        if((x.n/x.k)*x.o->cost[j]*128>(128-x.n*b[j])*p.cost[j])return false;
    return true;
}
void primitive(const Phases&p){
    assert(p[6].cost==D5{});
    for(int i:{4,5})for(auto r:p[i].rows)for(auto&c:r->rows)
        for(auto u:c)assert(!u.a&&abs(u.b)<=3);
}
bool real(const Item&x){
    if(!fullorbit1791::full(x.c))return false;
    for(int j=0;j<4;j++)if(x.c[2*j+1])return false;
    return true;
}
void test(const Basis&H,const Regular&w,const Phases&p){
    assert(fiveorbit1791::classes5(w,p,true)==16);
    primitive(p);
    auto rows=ynorm1791::list(H,p[0]);
    assert(p[0].cost[3]==256);
    for(auto&x:rows){
        if(x.o->cost[1]||!x.t||!bessel(x,p[0]))continue;
        assert(x.n==8);
        if(real(x)){
            assert(x.t==4);
            int q=0;
            for(int a:x.r){assert(!(a%4));q+=a*a;}
            assert(q==16);
        }else{
            assert(x.t==2&&(8/x.k)*x.o->cost[3]==p[0].cost[3]);
            auto a=ynorm1791::parts(x.r);
            assert(abs(a[1])==4);
        }
    }
}
template<class Action>void run(Action action){
    int total=0,cut=0;set<int> orders;
    const energy1791::Key triple={32,32,24,24,24,0,0,32,32,-16,-16,-16};
    fullorbit1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==triple&&j==32&&z[R+3]){
            assert(abs(z[R+3])==P/4);
            for(int k=2;k<5;k++)assert(!z[V+k]);
            if(!cut)assert((ynorm1791::units(H)==set<int>{120,128,129,262,263,510}));
            test(H,e.w,p);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Transitive support "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==8&&total==152&&orders.size()==9);
}
}
#ifndef OCT60_TRANSITIVE_EXTRA
int main(){wide::init();energy1791::read();transitive1791::run([](auto&&...){});}
#endif
