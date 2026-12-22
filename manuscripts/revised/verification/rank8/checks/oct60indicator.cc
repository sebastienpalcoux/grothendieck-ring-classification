// Four independent columns orthogonal to the central indicator vector.
#define OCT60_PROJECT_EXTRA
#include "oct60project.cc"

namespace indicator1791{
using namespace gg;
using Phases=span1791::Phases;
namespace yn=ynorm1791;
void test(const Basis&H,Phases p){
    imaginary1791::units(H,18);
    contactcost1791::shorten(p,H);
    auto test=halfstep1791::tests(H);
    int count=0;
    for(auto o:p[0].rows){
        auto c=doublebudget1791::row(o);
        int t=c[0]*c[0]+c[1]*c[1],d=0;
        assert(t);
        while(t%2==0){++d;t/=2;}
        int f=1<<(d/2);
        if(f>4)continue;
        for(int l=0;l<4;l++)assert((c[2*l]-c[2*((l+2)%4)])%(2*f)==0);
        auto tag=yn::rhs(c,test);
        int k=o->rows.size();
        for(int m:{4,8})if(k<=m&&yn::action(c,m)&&(d||m==8)){
            assert(m%k==0);
            auto cost=o->cost;
            for(int&x:cost)x*=m/k;
            if(!below(cost,p[0].cost))continue;
            for(int a=-4;a<=4;a+=f)for(int b=-4;b<=4;b+=f){
                if(!a&&!b)continue;
                if(!(a+b))continue;
                yn::D r={a,b,a,b};
                if(yn::key(r,test)!=tag)continue;
                if(m*(a+b)*(a+b)*p[0].cost[2]>64*(p[0].cost[2]-cost[2]))continue;
                if(m*(a-b)*(a-b)*p[0].cost[4]>64*(p[0].cost[4]-cost[4]))continue;
                assert(m==4&&abs(a+b)==4&&abs(a-b)==4);
                for(int j=0;j<4;j++)assert(abs(c[2*j])==4&&!c[2*j+1]);
                assert(cost[0]==p[0].cost[0]);++count;
            }
        }
    }
    assert(count>0);
}
void run(fiveorbit1791::Next action){
    int total=0,cut=0;set<int> orders;
    project1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(j==18){
            assert(energy1791::profile(z)==(energy1791::Key{16,32,16,32,16,16,0,0,32,0,-32,0}));
            assert(z[R]==P/2&&!z[R+1]&&!z[R+2]&&!z[R+3]&&abs(z[R+4])==P/4);
            assert(!z[V+2]&&!z[V+3]&&!z[V+4]);
            test(H,p);++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(total==4&&orders.size()==2&&cut==2);
    cout<<"Indicator contact "<<cut<<" "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_INDICATOR_EXTRA
int main(){wide::init();energy1791::read();indicator1791::run([](auto&&...){});}
#endif
