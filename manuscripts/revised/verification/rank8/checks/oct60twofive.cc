// Conductor 60. Vanishing against the Weyl element at five.
#define OCT60_TWOBOUND_EXTRA
#include "oct60twobound.cc"
namespace twofive1791 {
using namespace gg;
template<class Action>void run(Action action){
    const energy1791::Key profile={32,32,32,16,32,0,0,32,32,-32,0,-32};
    int counts[4]={},count=0;set<int>orders;
    twobound1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        auto k=energy1791::profile(z);
        int r=k[5];k[5]=0;
        if((signs&4)&&k==profile&&abs(z[V+3])==P/2){
            int s=z[R+3]*(z[V+3]>0?1:-1);
            if(!r&&s==0){++counts[0];return;}
            if(!r&&s==P/4){++counts[1];return;}
            if((!r||r==16)&&s==-P/4){++counts[2+(r==16)];return;}
        }
        ++count;orders.insert(j);
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(counts[0]==116&&counts[1]==32&&counts[2]==32&&counts[3]==20);
    assert(count==1162&&orders.size()==31);
    cout<<"Two five "<<count<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_TWOFIVE_EXTRA
int main(){
    wide::init();
    energy1791::read();
    twofive1791::run([](auto&&...){});
}
#endif
