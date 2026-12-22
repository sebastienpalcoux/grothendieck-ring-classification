// A contraction on the four entries of each phase in the conductor-five mode.
#define OCT60_PAIREDCOST_EXTRA
#include "oct60pairedcost.cc"
namespace tilt1791 {
using namespace gg;
template<class Action> void run(Action action){
    int n=0,removed=0,pairs=0;
    set<int> all,orders;
    pairedcost1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(signs&8){
            if(!z[gg::R+3]&&!z[V+3]&&fiveorbit1791::classes5(e.w,p)==16){
                int a=z[gg::R+2], b=z[gg::R+4];
                assert(!(a%(P/4)) && !(b%(P/4)) && (a+b)%(P/2));
                ++removed;
                return;
            }
            ++pairs;orders.insert(j);
        }
        ++n;all.insert(j);
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Four entries "<<removed<<" "<<pairs<<" "<<orders.size()<<" "<<n<<" "<<all.size()<<endl;
}
}
#ifndef OCT60_TILT_EXTRA
int main(){
    wide::init();
    energy1791::read();
    tilt1791::run([](auto&&...){});
}
#endif
