// Applying the odd Weyl to a short vector from the dyadic character algebra.
#define OCT60_IMAGINARY_EXTRA
#include "oct60imaginary.cc"
namespace twopure1791 {
using namespace gg;
namespace fo=fiveorbit1791;
using Phases=span1791::Phases;
using Rows=vector<const Orbit*>;
using gain::div;
int sign(int g){return 1-2*(g/2%2);}
bool pure(const Rows&r){
    for(auto o:r)for(auto&v:o->rows){
        if(abs(v[0].a)!=4&&abs(v[0].a)!=8)return false;
        for(int i=0;i<8;i++)if(v[i].b||v[i].a!=v[0].a*sign(i))return false;
    }
    return true;
}
// Each option at phase one or minus one is pure or meets the four-entry condition.
void check(const Regular&w,Phases p){
    for(int k=0;k<2;k++){
        vector<Rows> lists;
        fo::classes5(w,p,false,0,&lists);
        for(auto&r:lists)assert(pure(r)||fo::shape(r));
        swap(p[0],p[1]);
    }
}
// The obstruction when both supports are pure. Precision sixteen in q suffices.
void vacuum(const Regular&w,const wjoint::Vacuum&v){
    auto&c=w.a[0];
    Gs z;
    for(int g=0;g<8;g++){
        auto t=gg::ratio(c[dd[g][2]],c[g]);
        assert(t.a%2==1&&t.b%2==0);
        z[g]=(t+Ga{1,0})*sign(g);
    }
    auto test=[&](const F&q){
        F a{},b{};
        for(int g=0;g<8;g++){
            auto u=expand(q,G[g]);a=a+z[g].a*u;b=b+z[g].b*u;
        }
        return div(a+s*b,64)&&div(b,32);
    };
    for(int i=0;i<8;i++)assert(test(mon(i,16)));
    for(auto q:v.q)assert(!test(q));
}
void run(fo::Next action){
    int total=0;Vec<2> cut{};set<int> orders;
    imaginary1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(z[T]==P/2&&!(j==18&&!z[V+4])){
            assert(z[R]==P/2&&!z[V]&&!z[R+1]&&z[V+1]==P&&z[T+1]==P);
            assert(!z[R+3]&&abs(z[R+2])+abs(z[R+4])==P/4);
            contactcost1791::shorten(p,H);
            check(e.w,p);
            vacuum(e.w,v);
            if(z[T+2]==P/2){
                assert(z[T+3]==P&&z[T+4]==P/2);
                ++cut[0];
            }else{
                assert(j==32);
                for(int i=2;i<5;i++)assert(z[T+i]==3*P/4&&!z[V+i]);
                assert(halfstep1791::types(j,H,p)==3);
                ++cut[1];
            }
            return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert((cut==Vec<2>{34,4}));
    cout<<"Pure pairs "<<cut[0]<<" "<<cut[1]<<" "<<total<<" "<<orders.size()<<endl;
    assert(total==50&&orders.size()==5);
}
}
#ifndef OCT60_TWOPURE_EXTRA
int main(){wide::init();energy1791::read();twopure1791::run([](auto&&...){});}
#endif
