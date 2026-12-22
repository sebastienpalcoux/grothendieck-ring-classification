// The remaining two imaginary phases of the conductor-five mode.
#define OCT60_HALFSTEP_EXTRA
#include "oct60halfstep.cc"
namespace imaginary1791 {
using namespace gg;
namespace sn=sixnorm1791;
namespace cc=contactcost1791;
namespace ts=twosupport1791;
namespace db=doublebudget1791;
namespace yn=ynorm1791;
namespace qt=quantum1791;
using Phases=sn::Phases;
using D=sn::D;

// The unit classes on all off-induction rows, without any moment test.
void units(const Basis&A,int idx){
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
           if(z.code==510)assert(z.mode==4);
           codes.insert(z.code);
        }
    };
    visit(visit,0,{});
    if(idx==38)assert((codes==set<int>{120,128,263}));
    else assert((codes==set<int>{120,128,129,262,263,510}));
}

void first(const Shell&A){
    assert(A.cost[2]==256);
    for(auto o:A.rows){
        auto c=db::row(o);
        if(db::odd(c)||o->cost[4]||!o->cost[2])continue;
        int k=o->rows.size();
        for(int m:{4,8})if(k<=m&&(m==8||yn::action(c,4))){
            auto cost=o->cost;
            for(int&v:cost)v*=m/k;
            if(below(cost,A.cost))assert(cost[2]==256);
        }
    }
}

void second(const Basis&H,const Phases&p,int idx){
    transitive1791::primitive(p);
    auto tests=yn::parity(H);
    for(auto o:p[0].rows){
        auto c=db::row(o);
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
            if(m==8||qt::twenty(c))assert(cost[3]%128==0);
            if(f>4)continue;
            for(int a=-4;a<=4;a+=f)for(int b=-4;b<=4;b+=f)
            for(int h=-4;h<=4;h+=f)for(int j=-4;j<=4;j+=f){
                D r={a,b,h,j};
                bool at12=yn::sum(r)&&(m==8||(yn::action(c,4)&&a==h&&b==j));
                bool at20=(a!=h||b!=j)&&(m==8||(qt::twenty(c)&&a==-h&&b==-j));
                if(!at12&&!at20)continue;
                yn::Item x{m,d,k,c,r,o};
                if(!transitive1791::bessel(x,p[0])||yn::key(r,tests)!=tag)continue;
                if(transitive1791::real(x)){
                    assert(m==8&&d==4&&a*a+b*b+h*h+j*j==16);
                    continue;
                }
                assert(idx==32&&d==2&&!cost[2]&&!cost[4]);
                auto u=yn::parts(r);
                if(at12)assert(m==8&&abs(u[0])==4&&abs(u[1])==4&&cost[3]==256);
                if(at20){
                    assert(m==4&&cost[3]==128&&u[2]*u[2]+u[3]*u[3]==16);
                    assert(abs(c[1])==2&&abs(c[3])==2);
                }
            }
        }
    }
}
void last(const Regular&w,const Shell&A){
    // Only odd Gaussian norms on the support of the last four columns.
    sn::Search s(w,A);
    int count=0;
    s.inspect([&](const Vec<6>&ls){
        ++count;
        for(int k:ls)if(k>=0)assert(db::odd(s.options[k].rows[0].first));
    });
    assert(count==2293);
}
void run(fiveorbit1791::Next action){
    int total=0;Vec<4> cut{};set<int> orders,seen;
    halfstep1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(!z[T+1]){
            assert(z[T]==P&&z[V]==P&&z[V+1]==-P&&z[R]==P/2&&!z[R+1]);
            assert(!z[R+2]&&abs(z[R+4])==P/4);
            assert(fiveorbit1791::classes5(e.w,p,false,2)==16);
            if(z[T+2]==P/2){
                assert(z[T+3]==P&&z[T+4]==P/2);
                if(z[V+2]){
                    assert(abs(z[V+2])==P/2&&miss);
                    ++cut[0];return;
                }
                assert(j==18||j==32);
                if(seen.insert(j).second)units(H,j);
                first(p[0]);
                ++cut[1];return;
            }
            assert(j==32||j==38);
            if(seen.insert(j).second)units(H,j);
            for(int k=2;k<5;k++)assert(z[T+k]==3*P/4&&!z[V+k]);
            assert(!z[R+3]||abs(z[R+3])==P/4);
            cc::shorten(p,H);second(H,p,j);
            if(z[R+3])++cut[2];
            else{
                assert(j==32);last(e.w,p[0]);++cut[3];
            }
            return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert((cut==Vec<4>{16,4,8,2}));
    cout<<"Imaginary pair";for(int x:cut)cout<<" "<<x;
    cout<<" "<<total<<" "<<orders.size()<<endl;
    assert(total==88);
}
}
#ifndef OCT60_IMAGINARY_EXTRA
int main(){wide::init();energy1791::read();imaginary1791::run([](auto&&...){});}
#endif
