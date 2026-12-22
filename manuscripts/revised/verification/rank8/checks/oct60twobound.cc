// Conductor 60. Two real modes bound one complex coefficient.
#define OCT60_TWOSUPPORT_EXTRA
#include "oct60twosupport.cc"
namespace twobound1791 {
using namespace gg;
template<class Action>void run(Action action){
    const energy1791::Key profile={32,0,32,16,32,16,0,32,-32,-32,0,-32};
    int count=0,removed=0;set<int>orders;
    twosupport1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==profile&&(signs&1)){++removed;return;}
        ++count;orders.insert(j);
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(removed==162&&count==1362&&orders.size()==39);
    cout<<"Two modes "<<removed<<" "<<count<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_TWOBOUND_EXTRA
int main(){
    wide::init();
    energy1791::read();
    twobound1791::run([](auto&&...){});
}
#endif
