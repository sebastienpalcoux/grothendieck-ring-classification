// Conductor 60, class 1791, at dyadic level eight on induction.
// Use the same input as oct60energy.cc.
#define OCT60_TOP_EXTRA
#include "oct60top.cc"

namespace separate1791 {
using namespace gg;
template<class Action>void run(Action action){
    // Entries of the table at scale 16. energy1791 uses 32.
    const energy1791::Key profiles[]={
        {16,16, 8, 8, 8, 8,0,16,16,  0,0,  0},
        { 8,16,16, 8,16, 8,0, 0,16,-16,0,-16}};
    Vec<2> total{}, removed{};
    int count=0; set<int> orders;
    top1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p){
        auto k=energy1791::profile(z);
        for(int s=0;s<2;s++){
            bool match=true;
            for(int i=0;i<12;i++)if(k[i]!=2*profiles[s][i])match=false;
            if(!match)continue;
            ++total[s];
            // Force the separation check independently of the direct test.
            int x=e.e.status(z,regular60::pure(z)?2:1,&e.good,true);
            if(x){++removed[s];return;}
        }
        ++count;orders.insert(j);
        action(j,H,z,mask,e,v,p);
    });
    assert((total==Vec<2>{760,336}&&removed==Vec<2>{618,176}));
    assert(count==2086&&orders.size()==43);
    cout<<"Separation "<<removed[0]<<" "<<removed[1]<<" "<<count<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_SEPARATE_EXTRA
int main(){
    wide::init();
    energy1791::read();
    separate1791::run([](auto&&...){});
}
#endif
