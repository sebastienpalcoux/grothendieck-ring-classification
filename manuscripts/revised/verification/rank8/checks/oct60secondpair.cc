// Conductor sixty. Input as in oct60twosupport.
#define OCT60_SIXNORM_EXTRA
#include "oct60sixnorm.cc"
namespace secondpair1791{
using namespace gg;
using Phases=span1791::Phases;

void discrepancy(const Regular&w){
    // The left side of (oct60regular) minus 16, at i=0.
    static const auto data=regular60::samples();
    for(const auto&a:data){
        F u=(-16)*one,v{};
        for(int g:{0,1,4,5}){
            Ga c=w.a[0][g],b=w.a[1][g];
            assert((c.norm()&1)&&b.a==8&&!b.b);
            Ga f=(c.inv()*rem(invodd(c.norm()),64)).red(64);
            u=u+f.a*a.q2[g]-(8*f.a)*a.b[g];
            v=v+f.b*a.q2[g]-(8*f.b)*a.b[g];
        }
        assert(sixnorm1791::divides(u+s*v-32*one,64));
        assert(sixnorm1791::divides(v,32));
    }
}
bool profile(const Z&z){
    return z[T]==P/2&&z[T+1]==P&&!z[R]&&!z[R+1]&&!z[V]&&z[V+1]==P
            &&z[T+2]==3*P/4&&z[T+3]==3*P/4&&z[T+4]==3*P/4;
}
bool check(int j,const Z&z,const Regular&w,const Phases&p){
    assert(j==32||j==38);
    discrepancy(w);
    for(int i=2;i<=4;i++)assert(!z[V+i]&&z[N+i]==-P/2);
    vector<vector<const Orbit*>> lists;
    fiveorbit1791::classes5(w,p,false,0,&lists);
    bool allow=false;
    for(auto&l:lists)for(auto o:l){
        const auto& c=o->rows[0];int k=0;
        for(int i=0;i<8;i++)k+=angle60::eta(i)*c[i].a;
        if(abs(k)==64)continue;
        if(abs(k)==32){
            for(int i=0;i<8;i++)assert(8*c[i].a==k*angle60::eta(i));
            continue;
        }
        assert(abs(k)==16&&j==38&&o->rows.size()==8);
        if(c[0].norm()%2==0)allow=true;
    }
    return allow;
}
template<class Action>void run(Action action){
    int total=0,cut=0,hits=0;
    set<int> orders;
    sixnorm1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(profile(z)){
            if(!check(j,z,e.w,p)){++cut;return;}
            assert(j==38&&abs(z[R+2])==P/4&&!z[R+3]&&!z[R+4]);
            ++hits;
        }
        ++total;orders.insert(j);
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Second pair "<<cut<<" "<<hits<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==16&&hits==2&&total==204&&orders.size()==21);
}
}
#ifndef OCT60_SECONDPAIR_EXTRA
int main(){wide::init();energy1791::read();secondpair1791::run([](auto&&...){});}
#endif
