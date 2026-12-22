// Pure conductor-twenty support on the primitive eighth roots.
// Use the same input as oct60energy.cc.
#define OCT60_SEPARATE_EXTRA
#include "oct60separate.cc"
namespace eighth1791 {
using namespace gg;
void verify(const span1791::Phases&p){
    int cap=0;
    for(int i:{4,5}){
        auto&l=p[i];cap+=l.cost[3];
        for(int k:{0,1,2,4})assert(!l.cost[k]);
        assert(l.cost[3]==0||l.cost[3]==256||l.cost[3]==512);
        for(auto r:l.rows){
            assert(r->rows.size()==2);
            for(auto&c:r->rows){
                int a=c[0].b,b=c[2].b;
                Vec<4> x={a,b,-a,-b};
                for(int g=0;g<8;g++)
                    assert(!c[g].a&&c[g].b==(1-2*(g%2))*x[g/2]);
                a=abs(a);b=abs(b);if(a>b)swap(a,b);
                assert((a==2&&(b==2||b==6))||(a==4&&b==4));
                assert(r->cost[3]==8*(a*a+b*b));
            }
        }
    }
    assert(cap==512);
}
template<class Action>void run(Action action){
    const energy1791::Key profile={16,32,32,16,32,16,0,0,32,-32,0,-32};
    int count=0,removed=0;set<int>orders;
    separate1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p){
        if(energy1791::profile(z)==profile){
            verify(p);++removed;return;
        }
        ++count;orders.insert(j);
        action(j,H,z,mask,e,v,p);
    });
    assert(removed==160&&count==1926&&orders.size()==42);
    cout<<"Eighth "<<removed<<" "<<count<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_EIGHTH_EXTRA
int main(){
    wide::init();
    energy1791::read();
    eighth1791::run([](auto&&...){});
}
#endif
