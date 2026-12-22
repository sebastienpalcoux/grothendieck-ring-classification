// The half-mass case at fifteen and the other two contact orbits.
#define OCT60_QUANTUM_EXTRA
#include "oct60quantum.cc"
namespace halfstep1791 {
using namespace gg;
namespace sn=sixnorm1791;
namespace cc=contactcost1791;
namespace db=doublebudget1791;
namespace yn=ynorm1791;
namespace ts=twosupport1791;
using D=sn::D;
using Phases=sn::Phases;
using gain::div;

// The extra nonvanishing at twenty in code 510.
set<int> units(const Basis&A){
    Basis B=gain::sum_order(A);vector<F> L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    set<int> codes;
    auto visit=[&](auto&&self,int i,F a)->void{
        if(i<8){
            for(int j=0;j<16;j+=D[i][i],a=a+D[i])self(self,i+1,a);
            return;
        }
        a=gain::reduce(a,16);
        if(residue(a)!=one||ts::projective(a,16)!=a||rem(pairing(a,one),32))return;
        for(auto z:ts::classes16(a)){
           if(z.code==510){assert(z.mode==4);assert(rem(pairing(a,s),32)); // conductor twelve
              F t=a-expand(a,G[1]);assert(!div(t-expand(t,G[4]),16));}
           codes.insert(z.code);
        }
    };
    visit(visit,0,{});
    return codes;
}
yn::Parity tests(const Basis&H){
    auto b=yn::parity(H);
    int k=0;
    for(auto a:H)for(auto&g:G){
        auto x=expand(a,g);
        for(int j=0;j<4;j++){
            auto t=s*(expand(x,G[2*j])+expand(x,G[2*j+1]));
            b[k].x[j]=b[k].x[j]-t;
            b[k].x[(j+2)%4]=b[k].x[(j+2)%4]+t;
        }
        ++k;
    }
    return b;
}
int types(int j,const Basis&H,Phases p){
    cc::shorten(p,H);
    auto test=tests(H);
    int mask=0;
    for(auto o:p[0].rows){
        auto c=db::row(o);
        int t=c[0]*c[0]+c[1]*c[1],d=0;
        assert(t);
        while(t%2==0){++d;t/=2;}
        if(d==0&&j==38)continue;
        assert(d%2==0);
        int f=1<<(d/2);
        for(int l=0;l<4;l++)assert((c[2*l]-c[2*((l+2)%4)])%(2*f)==0);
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
                    continue;
                }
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
    return mask;
}
void run(fiveorbit1791::Next action){
    int total=0,cut=0;set<int> orders,seen;
    const energy1791::Key triple={16,32,24,24,24,16,0,0,32,-16,-16,-16};
    quantum1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==triple){
            assert(j==32||j==38);
            for(int k=2;k<5;k++)assert(!z[V+k]);
            if(seen.insert(j).second){
                set<int> codes=units(H);
                if(j==32)assert((codes==set<int>{120,128,129,262,263,510}));
                else assert((codes==set<int>{120,128,263}));
            }
            if(j==38)assert(!types(j,H,p));
            else {
                assert(types(j,H,p)==3);
                if(z[R+3])assert(abs(z[R+3])==P/4);
            }
            if(j==38||z[R+3]){++cut;return;}
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Second real component "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==14&&total==118&&orders.size()==9);
}
}
#ifndef OCT60_HALFSTEP_EXTRA
int main(){wide::init();energy1791::read();halfstep1791::run([](auto&&...){});}
#endif
