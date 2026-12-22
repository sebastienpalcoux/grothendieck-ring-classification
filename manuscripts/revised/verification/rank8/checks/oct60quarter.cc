// Compare the imaginary twists and the two real ones at conductor five.
#define OCT60_ABSORB_EXTRA
#include "oct60absorb.cc"
namespace quarter1791 {
using namespace gg;
template<class Action>void run(Action action){
    int total=0;set<int> orders;
    map<F,Vec<4>> counts;int imag=0;
    absorb1791::run([&](int j,const Basis&H,const Z&z,int mask,
             transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(z[T]==P&&z[T+1]==0){
            assert(z[V]==P&&z[V+1]==-P&&!z[gg::R+1]);
            int a=fiveorbit1791::classes5(e.w,p,false,2);
            F u{};for(int i=2;i<5;i++){
                u[i-2]=z[T+i]/(P/4);
                assert(z[T+i]==u[i-2]*(P/4));
            }
            assert(z[gg::R]==0||z[gg::R]==P/2);
            counts[u][0]++;
            ++imag;assert(a==16);
            if(a==16&&!z[gg::R]){
                assert(z[gg::R+2]==0);
                counts[u][1]++;return;
            }else if(a==16&&abs(z[gg::R+2])==P/4){
                assert(z[gg::R+4]==0);
                counts[u][1]++;return;
            }
        }
        if(z[T]==P&&z[T+1]==P&&z[gg::R]==P/2&&z[T+3]==P&&!(signs&8)){
            assert(z[V]==P&&z[V+1]==P&&!z[gg::R+1]);
            F u{};for(int i=2;i<5;i++){
                u[i-2]=z[T+i]/(P/4);
                assert(z[T+i]==u[i-2]*(P/4));
            }
            int a=fiveorbit1791::classes5(e.w,p,true);
            counts[u][0]++;
            if(a==0){counts[u][2]++;return;}
            if(a!=16)counts[u][3]++;
            if(a==16&&z[T+2]==0){counts[u][1]++;return;}
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(imag==142);
    for(auto&[k,m]:counts){
        cout<<"Quarter";for(int i=0;i<3;i++)cout<<" "<<k[i];for(int a:m)cout<<" "<<a;
        cout<<endl;
    }
    cout<<"Quarter total "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_QUARTER_EXTRA
int main(){wide::init();energy1791::read();quarter1791::run([](auto&&...){});}
#endif
