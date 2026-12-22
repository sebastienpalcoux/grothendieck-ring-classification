// A common dyadic character on the two conductor-five supports.
#define OCT60_TWOPURE_EXTRA
#include "oct60twopure.cc"

namespace twotype1791 {
using namespace gg;
using twopure1791::Phases;
using twopure1791::sign;
namespace fo=fiveorbit1791;

// Bit 0 indicates the family using sigma*tau, bit 1 that using sigma.
// In order, the imaginary coefficients are a at twelve and b at sixty.
int kind(const Orbit&o){
    int m=3;
    for(auto&c:o.rows){
        if(abs(c[0].a)!=4)return 0;
        for(int i=0;i<8;i++)if(c[i].a!=sign(i)*c[0].a||
               c[i].b!=c[i&2].b*(1-2*(i%2)))return 0;
        int a=abs(c[0].b+c[2].b),b=abs(c[0].b-c[2].b);
        if(b&&!(a==2&&b==4))m&=2;
        if(a&&!(a==4&&b==2))m&=1;
    }
    return m;
}
void joint(const Regular&w,Phases p){
    // Check each marginal list, then rule out both mismatches.
    for(int l=0;l<2;l++){
        vector<twopure1791::Rows> selected;
        fo::classes5(w,p,false,0,&selected);
        for(auto&v:selected){
            assert(fo::shape(v));
            int m=3;
            for(auto o:v)m&=kind(*o);
            assert(m==1||m==2);
        }
        auto a=p;
        for(int r=0;r<2;r++){
            auto&v=a[r].rows;
            v.erase(remove_if(v.begin(),v.end(),[r](auto o){
                return o->cost[1]&&!(kind(*o)&(1<<r));
            }),v.end());
        }
        assert(!fo::classes5(w,a));
        swap(p[0],p[1]);
    }
}
Gs factor(const Regular&w,int k){
    Gs f;
    for(int g=0;g<8;g++)f[g]=(gg::ratio(w.a[0][dd[g][k]],w.a[0][g])+Ga{1,0})*sign(g);
    return f;
}
bool test(const F&q,const Gs&f){
    F a{},b{};
    for(int g=0;g<8;g++){
        F t=expand(q,G[g]);
        a=a+f[g].a*t;b=b+f[g].b*t;
    }
    return gain::div(a+s*b,64)&&gain::div(b,32);
}
void both(const Regular&w,const wjoint::Vacuum&v){
    for(int k:{2,3}){
        auto f=factor(w,k);
        for(int i=0;i<8;i++)assert(test(mon(i,16),f));
        for(auto q:v.q)assert(!test(q,f));
    }
}
void run(fo::Next action){
    int total=0;set<int> orders;Vec<3> cut{};
    twopure1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        int k=j==18?0:j==20?1:j==32?2:3;
        if(k<3&&z[T]==P&&!z[R+3]){
            assert(z[T+1]==P&&z[R]==P/2&&!z[R+1]&&z[V+1]==P&&z[V]==P);
            assert(contains(H,2*(2*phi-one)));
            contactcost1791::shorten(p,H);
            joint(e.w,p);both(e.w,v);
            ++cut[k];return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert((cut==Vec<3>{2,4,24}));
    cout<<"Two supports "<<cut[0]<<" "<<cut[1]<<" "<<cut[2]<<" "<<total<<" "<<orders.size()<<endl;
    assert(total==20&&orders.size()==4);
}
}
#ifndef OCT60_TWOTYPE_EXTRA
int main(){wide::init();energy1791::read();twotype1791::run([](auto&&...){});}
#endif
