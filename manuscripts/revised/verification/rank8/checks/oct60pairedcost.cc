// Compare both twist phases. Input as for oct60twosupport.cc.
#define OCT60_FIVEORBIT_EXTRA
#include "oct60fiveorbit.cc"
namespace pairedcost1791 {
using namespace gg;
template<class Action>void run(Action action){
    int total=0;set<int> orders;
    map<F,Vec<4>> cp;
    set<int> tested;
    fiveorbit1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(z[T]==P&&z[T+1]==P&&!z[gg::R]){
            assert(z[V]==P&&z[V+1]==P&&!z[gg::R+1]);
            F u{};
            for(int i=2;i<5;i++){
                u[i-2]=z[T+i]/(P/4);
                assert(z[T+i]==u[i-2]*(P/4));
            }
            if(u[1]==4||(u[0]==4&&u[1]==2&&u[2]==2)){
                if(tested.insert(j).second)
                    for(auto q:v.q)assert(!rem(pairing(q,::s),16));
                int a=fiveorbit1791::classes5(e.w,p,true);
                int c=a==0?0:a==1?1:!(a&~(2+16+128))?2:3;
                cp[u][c]++;
                if(c<=1){
                    assert((u[0]==2&&u[1]==4&&u[2]==2)||(u[0]==4&&u[1]==2&&u[2]==2));
                    return;
                }
                if(c==2&&u[1]==4)return;
            }
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    for(auto &[k,m]:cp){
        cout<<"Phase pair";
        for(int i=0;i<3;i++)cout<<" "<<k[i];for(int x:m)cout<<" "<<x;
        cout<<endl;
    }
    cout<<"Phase tests "<<tested.size()<<" "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_PAIREDCOST_EXTRA
int main(){wide::init();energy1791::read();pairedcost1791::run([](auto&&...){});}
#endif
