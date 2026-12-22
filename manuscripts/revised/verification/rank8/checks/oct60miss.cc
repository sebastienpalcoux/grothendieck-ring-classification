// Conductor 60. The joint cost when W misses the blocks at three.
#define OCT60_CONTACT_EXTRA
#include "oct60contact.cc"
namespace miss1791 {
using namespace gg;
template<class Action>void run(Action action){
    const energy1791::Key first={16,32,16,32,16,16,0,0,32,0,-32,0},
        second={32,0,16,32,16,16,0,32,-32,0,-32,0},
        third={32,32,16,32,16,0,0,32,32,0,-32,0};
    int count=0,a=0,b=0,c=0;set<int>orders;
    contact1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss){
        if(miss){
            auto k=energy1791::profile(z);
            int s=z[R+2],w=z[V+2];
            if(s<0||(!s&&w<0)){s=-s;w=-w;}
            bool both=s==P/4&&w==P/2;
            if(k==first&&(both||(s==0&&w==P/2)||(s==P/4&&w==0))){++a;return;}
            if(k==second&&both){++b;return;}
            if(k==third&&both){++c;return;}
        }
        ++count;orders.insert(j);
        action(j,H,z,mask,e,v,p,miss);
    });
    assert(a==256&&b==16&&c==24&&count==1524&&orders.size()==39);
    cout<<"Miss "<<a<<" "<<b<<" "<<c<<" "<<count<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_MISS_EXTRA
int main(){
    wide::init();
    energy1791::read();
    miss1791::run([](auto&&...){});
}
#endif
