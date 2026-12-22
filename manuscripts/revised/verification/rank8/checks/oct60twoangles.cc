// Both five-supports in two further level profiles.
#define OCT60_PERIOD_EXTRA
#include "oct60period.cc"

namespace twoangles1791 {
using namespace gg;
template<class Action>void run(Action action){
    int total=0,a=0,b=0;
    set<int> orders;
    period1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        auto u=z[T+2],t=z[T+3],w=z[T+4];
        if(t==P/2&&u+w==3*P/2&&(u==3*P/4||u==P)){
            assert(z[T]==P&&z[T+1]==P&&z[V]==P&&z[V+1]==P);
            assert(z[gg::R]==0&&z[gg::R+1]==0);
            for(int k=2;k<5;k++)assert(z[T+k]+z[gg::N+k]==P-z[T+k]);
            for(auto o:p[1].rows)if(o->cost[1]&&o->rows.size()>1)
                for(auto&r:o->rows)assert(r[0].norm()%2==1);
            // Bit 3*1+1. Each of the two supports has the four-entry shape.
            assert(fiveorbit1791::classes5(e.w,p,true)==16);
            if(u==P)++b;else ++a;
            return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Two angles "<<a<<" "<<b<<" "<<total<<" "<<orders.size()<<endl;
    assert(a==4&&b==8&&total==190&&orders.size()==19);
}
}
#ifndef OCT60_TWOANGLES_EXTRA
int main(){wide::init();energy1791::read();twoangles1791::run([](auto&&...){});}
#endif
