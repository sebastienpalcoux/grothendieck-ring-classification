// The remaining (2,7) profiles at dyadic valuation seven.
// C++17. Read the projection catalogue, signed lifts, flags and cases of
// octmultipairpeak and write filtered records in the same format.
#define OCTMULTIPAIRPEAK_INCLUDE
#include "octmultipairpeak.cc"

namespace pairbalanced120 {
using namespace pairpeak120;
using pairwhole120::Indices;
using pairwhole120::Joint;
using saturate120::Grid;
using saturate120::System;
using saturate120::Matrix;
using Profile=array<int,4>;

bool sharp(const LowRecord&r){
    for(int k:{8,9,12,13})assert(r.p[k]%2048==0);
    Profile q{r.p[12]/2048,r.p[13]/2048,r.p[8]/2048,r.p[9]/2048};
    if(q==Profile{16,0,-10,32}||q==Profile{16,0,-10,28})return true;
    assert((q==Profile{16,0,-14,32}||q==Profile{8,16,-14,28}||
            q==Profile{8,24,-10,32}));
    return false;
}
void mesh(const Basis&E){
    F u=basis[3]-3*::x,t=prod(prod(u,basis[2]-2*::one),2*::phi-::one);
    int a=32,b=32;
    for(auto z:E){
        a=gcd(a,pairing(u,z));b=gcd(b,pairing(t,z));
    }
    assert(a==8&&b==8);
}
// Both negative normalized coefficients must be integral at two.
void values(Odd&O,const Basis&E,const LowRecord&r,const Signed&a){
    auto H=O.H;low120::impose(H,E,0);O.add(H,a.restore(r));
    assert(O.ok(H));
    for(int k:{4,7})for(int bit=1;bit<32;bit*=2){
        auto M=H;
        O.eq(M,{},(k==4?2:30)*next120::radical_form(k),{},bit,
             four120::m0/(2*bit));
        assert(!O.ok(M));
    }
}
void parity(const Grid&G,const Matrix&M){
    assert(G.i==2&&G.j==7);
    auto system=G.system(M);
    for(int l:{0,4}){
        auto A=system.T;
        System::Row z{};
        int d=System::m/64;
        z[G.k+14]=d;z[G.l+7]=2*d;z[G.k+7]=l*d;
        A.add(z);
        z[G.l+7]=z[G.k+7]=0;
        assert(!A.add(z));
    }
}
// Try integral U on both supports. A regular orbit on U_2 is
// impossible by the primitive label, even on the other profiles.
void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream src(argv[2],ios::binary),flags(argv[3],ios::binary),cases(argv[4],ios::binary);
    ofstream dst(argv[5],ios::binary),out(argv[6],ios::binary),kinds(argv[7],ios::binary);
    assert(src&&flags&&cases&&dst&&out&&kinds);
    Clip c;Signed a;Universal U;
    map<int,Check> checks;
    map<int,nine120::Bank> banks;
    map<int,Odd> odds;
    map<F,Global> global;
    map<pair<int,int>,map<Indices,int>> memo;
    set<int>P,I;set<Basis>E;
    int n=0,other=0,count=0,patterns=0,tested=0,kept=0;
    while(a.read(src)){
        int flag=flags.get(),kind=cases.get();n++;
        assert(0<flag&&flag<=64&&0<=kind&&kind<8);
        auto&r=L.at(a.pos-1);
        if(pairmask(r)==9){
            count++;
            assert(flag==64&&!kind&&!a.xy[2]&&!a.xy[8]);
            int e=c.tighten(r,a,other_label(9));
            auto&W=c.E[e];
            auto [h,fresh]=checks.try_emplace(e,W);
            if(fresh){assert(h->second.allowed==200);mesh(W);}
            Grid G(9,r,O.at(r.id),W);
            auto M=matrix(r,a);
            auto [p,start]=memo[{a.pos,e}].try_emplace(Indices(G,M,a));
            if(start){
                patterns++;
                auto&A=global.try_emplace(F{e,2},2,7,W,U).first->second;
                auto&B=global.try_emplace(F{e,7},7,2,W,U).first->second;
                Joint J(G,M,a,A,B);
                p->second=J.result;
                for(auto&t:J.left){
                    assert(t.size()==2);
                    for(auto z:t)assert(z[0]==4&&((z[1]&255)==60||(z[1]&255)==84)
                                       &&z[2]==8&&z[3]==1&&z[4]==0);
                }
            }
            auto x=column(r,a);
            for(auto z:local_row(x))assert((z-four120::Z{1}).div(2));
            if(p->second){
                tested++;
                auto&bank=banks.try_emplace(e,W).first->second;
                nine120::Rows D(G,M);
                int t=bank.tag(0,x);
                for(auto [u,v]:D.pairs){
                    auto&l=D.A[u];auto&m=D.A[v];
                    int i=bank.tag(l.m,l.x,l.b),j=bank.tag(m.m,m.x,m.b);
                    assert(!bank.solve(t,i,j));
                }
            }
            if(sharp(r)){
                assert(!a.xy[5]&&!a.xy[11]);
                auto&odd=odds.try_emplace(r.id,5,0,O.at(r.id)).first->second;
                values(odd,W,r,a);parity(G,M);
                continue;
            }
            other++;
        }
        a.write(dst);out.put(char(flag));kinds.put(char(kind));kept++;
        P.insert(a.pos);I.insert(r.id);E.insert(r.E);
    }
    dst.close();out.close();kinds.close();
    assert(n==10498&&src.eof()&&flags.get()==-1&&cases.get()==-1);
    assert(dst&&out&&kinds);
    cout<<"Integral attempt "<<count<<" "<<checks.size()<<" "<<patterns<<" "<<tested<<endl;
    cout<<"Other profiles "<<other<<endl;
    cout<<"Retained "<<kept<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRBALANCED_INCLUDE
int main(int argc,char**argv){assert(argc==8);pairbalanced120::run(argv);}
#endif
