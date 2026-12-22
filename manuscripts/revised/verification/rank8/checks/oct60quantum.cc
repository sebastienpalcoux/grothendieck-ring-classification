// Induction contacts of two short columns, order 38.
#define OCT60_CONTACTCOST_EXTRA
#include "oct60contactcost.cc"
namespace quantum1791 {
using namespace gg;
namespace sn=sixnorm1791;
namespace cc=contactcost1791;
namespace ts=twosupport1791;
namespace db=doublebudget1791;
namespace yn=ynorm1791;
using C=sn::C;
using D=sn::D;
using Phases=sn::Phases;

// Stabilizer of a four-position orbit meeting induction at five.
bool twenty(const C&c){
    for(int i=0;i<4;i++)if(c[i]!=-c[i+4])return false;
    return true;
}
void rotations(const Basis&H,const Phases&p){
    transitive1791::primitive(p);
    auto tests=yn::parity(H);
    for(auto o:p[0].rows){
        C c=db::row(o);
        if(db::odd(c))continue;
        int n=c[0]*c[0]+c[1]*c[1],d=0;
        assert(n>0);
        while(n%2==0){n/=2;d++;}
        int f=1<<(d/2),k=o->rows.size();
        assert(d>=2);
        auto tag=yn::rhs(c,tests);
        for(int m:{4,8})if(k<=m){
            auto cost=o->cost;
            for(int&v:cost)v*=m/k;
            if(!below(cost,p[0].cost))continue;
            if(m==8||yn::action(c,4))assert(cost[2]%128==0);
            if(m==8||twenty(c))assert(cost[3]%128==0);
            if(f>4)continue;
            for(int a=-4;a<=4;a+=f)for(int b=-4;b<=4;b+=f)
            for(int h=-4;h<=4;h+=f)for(int j=-4;j<=4;j+=f){
                D r={a,b,h,j};
                bool first=yn::sum(r)&&(m==8||(yn::action(c,4)&&a==h&&b==j));
                bool second=(a!=h||b!=j)&&(m==8||(twenty(c)&&a==-h&&b==-j));
                if(!first&&!second)continue;
                yn::Item x{m,d,k,c,r,o};
                if(!transitive1791::bessel(x,p[0])||yn::key(r,tests)!=tag)continue;
                assert(m==8&&d==4&&transitive1791::real(x));
                assert(a*a+b*b+h*h+j*j==16);
            }
        }
    }
}
int test(const Basis&H,const Regular&w,Phases p,int idx){
    cc::shorten(p,H);
    rotations(H,p);
    auto v=p;
    for(int i=0;i<2;i++){
        auto&a=v[i].rows;
        a.erase(remove_if(a.begin(),a.end(),[](auto o){return !db::regular(db::row(o));}),a.end());
    }
    assert(!(fiveorbit1791::classes5(w,v,true)&~16));
    int count=0;
    assert(p[0].cost[idx]==256);
    sn::Search s(w,p[0]);
    s.inspect([&](const Vec<6>&ls){
        ++count;
        for(int k:ls)if(k>=0){
            auto&o=s.options[k];
            assert(!o.cost[idx]||db::odd(o.rows[0].first));
        }
    });
    return count;
}
void run(fiveorbit1791::Next action){
    int total=0,cut=0;set<int> orders;
    const energy1791::Key triple={32,32,24,24,24,0,0,32,32,-16,-16,-16};
    cc::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==triple&&j==38){
            for(int k=2;k<5;k++)assert(!z[V+k]);
            assert(abs(z[R+2])+abs(z[R+3])==P/4);
            if(!cut)assert((yn::units(H)==set<int>{120,128,263}));
            int idx=z[R+2]?2:3;
            int n=test(H,e.w,p,idx);
            assert(n==(idx==2?6566:1642));
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Contact steps "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==6&&total==132&&orders.size()==9);
}
}
#ifndef OCT60_QUANTUM_EXTRA
int main(){wide::init();energy1791::read();quantum1791::run([](auto&&...){});}
#endif
