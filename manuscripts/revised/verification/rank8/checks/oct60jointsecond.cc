#define OCT60_TWOTYPE_EXTRA
#include "oct60twotype.cc"

namespace jointsecond1791 {
using namespace gg;
namespace sn=sixnorm1791;
namespace cc=contactcost1791;
namespace db=doublebudget1791;
namespace yn=ynorm1791;
namespace ts=twosupport1791;
using D=sn::D;
using Phases=sn::Phases;
using gain::div;

// Real part of V is again zero off induction. Include contacts at twelve and twenty.
int types(int j,const Basis&H,Phases p){
    cc::shorten(p,H);
    transitive1791::primitive(p);
    auto test=yn::parity(H);
    int mask=0;
    for(auto o:p[0].rows){
        auto c=db::row(o);
        int t=c[0]*c[0]+c[1]*c[1],d=0;
        assert(t);
        while(t%2==0){++d;t/=2;}
        if(d==0&&j==38)continue;
        assert(d%2==0);
        int f=1<<(d/2);
        
        if(f>4)continue;
        auto key=yn::rhs(c,test);
        int z=f==1?5:4;
        int k=o->rows.size();
        for(int m:{4,8})if(k<=m){
            assert(m%k==0);
            auto cost=o->cost;
            for(int&x:cost)x*=m/k;
            if(!below(cost,p[0].cost))continue;
            for(int a=-z;a<=z;a+=f)for(int b=-z;b<=z;b+=f)
            for(int h=-z;h<=z;h+=f)for(int l=-z;l<=z;l+=f){
                D r={a,b,h,l};
                auto u=yn::parts(r);
                bool first=u[0]&&(m==8||(yn::action(c,4)&&a==h&&b==l));
                bool second=(u[2]||u[3])&&(m==8||(quantum1791::twenty(c)&&a==-h&&b==-l));
                if(!first&&!second)continue;
                yn::Item x{m,d,k,c,r,o};
                if(!transitive1791::bessel(x,p[0])||yn::key(r,test)!=key)continue;
                int n=u[2]*u[2]+u[3]*u[3];
                if(!d){
                    if(first&&m==8)assert(abs(u[0])==4);
                    if(second&&m==8)assert(n==16);
                }else if(d==4){
                    assert(m==8&&transitive1791::real(x)&&a*a+b*b+h*h+l*l==16);
                    mask|=4;
                }else{
                    assert(d==2&&j==32&&!cost[2]&&!cost[4]);
                    if(first){
                        assert(m==8&&abs(u[0])==4&&abs(u[1])==4&&!n&&cost[3]==256);
                        mask|=1;
                    }
                    if(second){
                        assert(m==4&&!u[0]&&!u[1]&&n==16&&cost[3]==128);
                        mask|=2;
                    }
                }
            }
        }
    }
    return mask;
}


void run(fiveorbit1791::Next action){
    int total=0,cut=0;set<int> orders;
    twotype1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(j==32){
            assert(z[T]==P&&z[T+1]==P&&z[R]==P/2&&!z[R+1]&&z[V+1]==P&&z[V]==P);
            for(int i=2;i<5;i++)assert(z[T+i]==3*P/4&&!z[V+i]);
            assert(abs(z[R+3])==P/4);
            cc::shorten(p,H);
            assert(types(j,H,p)==7);
            assert(fiveorbit1791::classes5(e.w,p,true)==16);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Joint separation "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==8&&total==12&&orders.size()==3);
}
}
#ifndef OCT60_JOINTSECOND_EXTRA
int main(){wide::init();energy1791::read();jointsecond1791::run([](auto&&...){});}
#endif
