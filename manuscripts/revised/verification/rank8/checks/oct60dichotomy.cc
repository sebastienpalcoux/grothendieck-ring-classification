// The support dichotomy at three.
#define OCT60_TWOANGLES_EXTRA
#include "oct60twoangles.cc"

namespace dichotomy1791 {
using namespace gg;
template<class Action>void run(Action action){
    int total=0,cut=0;
    set<int> orders;
    twoangles1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(z[T]==P&&z[T+1]==P&&z[gg::R]==0&&z[T+2]==P/2&&z[T+3]==P&&z[T+4]==P/2){
            assert(j==38&&miss&&(H[5]==F{0,0,0,0,0,4,0,4}));
            assert(z[V]==P&&z[V+1]==P&&z[gg::R+1]==0&&z[V+2]==0);
            for(auto o:p[0].rows)for(auto&row:o->rows)for(auto c:row)assert(c.a%2==0);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Dichotomy "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==2&&total==188&&orders.size()==19);
}
}
#ifndef OCT60_DICHOTOMY_EXTRA
int main(){wide::init();energy1791::read();dichotomy1791::run([](auto&&...){});}
#endif
