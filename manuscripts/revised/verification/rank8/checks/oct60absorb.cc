// Projection to the induction block at three. Same input as oct60tilt.
#define OCT60_TILT_EXTRA
#include "oct60tilt.cc"
namespace absorb1791 {
using namespace gg;
template<class Action> void run(Action action){
    int n=0,pairs=0,removed=0;
    set<int> all,orders;
    tilt1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(signs&8){
            assert(z[gg::R+3]==0 && (signs&4));
            assert(abs(z[gg::R+2])==P/4 && z[gg::R+4]==0);
            if(abs(z[V+3])==P/2){
                ++removed;
                return;
            }
            assert(!z[V+3]);
            for(int i:{4,5})for(auto r:p[i].rows)
                for(auto&u:r->rows)assert(abs(u[0].b)==abs(u[2].b));
            if(signs&2){++removed;return;}
            ++pairs;orders.insert(j);
        }
        ++n;all.insert(j);
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Level three "<<removed<<" "<<pairs<<" "<<orders.size()<<" "<<n<<" "<<all.size()<<endl;
}
}
#ifndef OCT60_ABSORB_EXTRA
int main(){
    wide::init();
    energy1791::read();
    absorb1791::run([](auto&&...){});
}
#endif
