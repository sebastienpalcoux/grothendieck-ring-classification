// Conductor sixty, h=16 and class 1791. Use the input of oct60energy.py.
#define OCT60_SPAN_EXTRA
#include "oct60span.cc"

namespace energy1791 {
using namespace gg;
using Key=Vec<12>;
map<Key,int> flags;
Key profile(const Z&z){
    Key k;int p=0;
    for(int i:{T,T+1,T+2,T+3,T+4,R,R+1,V,V+1,N+2,N+3,N+4}){
        assert(z[i]%(P/32)==0);k[p++]=z[i]/(P/32);
    }
    return k;
}
void read(){
    int n;cin>>n;assert(n==475);
    for(int j=0;j<n;j++){
        Key u;int flag;
        for(int&v:u)cin>>v;
        cin>>flag;
        assert(cin&&flags.emplace(u,flag).second);
    }
}
template<class Action>void run(Action action){
    set<Key> seen;
    int counts[3]={};
    set<int> orders;
    auto t=span1791::run([&](int j,const Basis&H,const Z&z,int mask,
                         transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p){
        Key k=profile(z);seen.insert(k);int flag=flags.at(k);
        ++counts[flag];
        if(flag==2){
            for(int r=0;r<2;r++)assert(2*z[T+r]-z[V+r]==P);
            orders.insert(j);
            action(j,H,z,mask,e,v,p);
        }
    });
    assert(t.tuples[5]==14106&&seen.size()==flags.size());
    assert(counts[0]==682&&counts[1]==3536&&counts[2]==6536&&orders.size()==46);
}
}
#ifndef OCT60_ENERGY_EXTRA
int main(){
    wide::init();
    energy1791::read();
    int n=0;set<int> ids;
    energy1791::run([&](int j,const Basis&,const gg::Z&,int,transfer::Evaluator&,
                           wjoint::Vacuum&,span1791::Phases&){++n;ids.insert(j);});
    cout<<n<<" "<<ids.size()<<endl;
}
#endif
