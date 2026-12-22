// Conductor 60, class 1791, h=16. Run with the input of oct60wide.py.
#define OCT60_WIDE_EXTRA
#define OCT60_RES_NO_BASE
#define OCT60_RES_EXTRA
#include "oct60wide.cc"
#include "oct60res.cc"

namespace span1791 {
using namespace gg;
using Phases=array<Shell,7>;
// As in oct60wide the last set has its orbit multiplicities doubled.
// Keep its original total cost and double each contributing orbit.
struct Rows {
    Phases phases;
    vector<Orbit> pairs;
    Rows(const Z&z,const transfer::Evaluator&e):phases(shells(z,32)){
        assert(phases[0].cost[0]>=0);
        D5 cap=phases[6].cost;
        for(int&c:cap){assert(c%2==0);c/=2;}
        pairs.reserve(e.good.size());
        for(const auto*r:e.good){
            const auto& p=r->orbit;
            for(int t=0;t<6;t++)if(below(p.cost,phases[t].cost))
                phases[t].rows.push_back(&p);
            if(below(p.cost,cap)){
                pairs.push_back(p);
                auto& x=pairs.back();
                for(int&c:x.cost)c*=2;
                x.rows.insert(x.rows.end(),p.rows.begin(),p.rows.end());
                phases[6].rows.push_back(&x);
            }
        }
    }
};
template<class Action>
wide::Totals run(Action action){
    return wide::run([&](int j,const Basis&H,const Z&z,int mask,
                         transfer::Evaluator&e,wjoint::Vacuum&v){
        Rows x(z,e);
        if(res1670::linear(e.w,x.phases))action(j,H,z,mask,e,v,x.phases);
    });
}
}
#ifndef OCT60_SPAN_EXTRA
int main(){
    wide::init();
    int count=0;set<int> indices;
    auto t=span1791::run([&](int j,const Basis&,const gg::Z&,int,
                          transfer::Evaluator&,wjoint::Vacuum&,span1791::Phases&){
        ++count;indices.insert(j);
    });
    cout<<t.tuples[5]<<" "<<t.orders[5]<<" "<<count<<" "<<indices.size()<<"\n";
}
#endif
