// Conductor 60. Orientation of the primitive rows at twenty.
#define OCT60_EIGHTH_EXTRA
#include "oct60eighth.cc"
namespace direction1791 {
using namespace gg;
template<class Action>void run(Action action){
    const energy1791::Key profile={32,32,32,16,32,0,0,32,32,-32,0,-32};
    int count=0,removed=0;set<int>orders;
    eighth1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p){
        if(energy1791::profile(z)==profile){
            eighth1791::verify(p);
            bool same=true;
            for(int i:{4,5})for(auto r:p[i].rows)
                for(auto&u:r->rows)if(abs(u[0].b)!=abs(u[2].b))same=false;
            if(same){++removed;return;}
        }
        ++count;orders.insert(j);
        action(j,H,z,mask,e,v,p);
    });
    assert(removed==106&&count==1820&&orders.size()==42);
    cout<<"Direction "<<removed<<" "<<count<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_DIRECTION_EXTRA
int main(){
    wide::init();
    energy1791::read();
    direction1791::run([](auto&&...){});
}
#endif
