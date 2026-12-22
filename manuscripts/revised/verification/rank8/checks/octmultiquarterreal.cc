// Signs and the first mixed product on the real columns.
// C++17 with assertions. Projection catalog, frame and third records.
#define OCTMULTIQUARTERZERO_INCLUDE
#include "octmultiquarterzero.cc"
namespace quarterreal120{
using namespace quarterlink120;
using quarterlink120::Input;
using quarterlink120::Datum;
using quarterlink120::Test;
using quarterlink120::Piece;
using quarterlink120::Low;
using quarterlink120::XList;
using quarterlink120::Traits;
using twins120::Banks;
int col(Z x,int n){return twins120::color(four120::Space::cv(x.divide(n/4)));}

struct Sig{int pos=0,l=0;};
struct Cells{
 Banks B;
 map<array<int,3>,Sig> K;
 Cells(const Basis&E):B(E){}
 Sig get(int m,int n,int c){
  auto [it,f]=K.try_emplace({m,n,c});Sig&g=it->second;if(!f)return g;
  F factor=power(half(power(rho,4,32)),n/4,16);
  for(auto&v:B.get(m,n))if(v.c==c&&(m&(1<<v.k))){
     F h=times2(v.z,factor,4);bool ok=1;
     for(int j:{1,2,4})if(times2(act(j,h)-sign(4,j)*h,power(rho,2,4),4)!=F{})ok=false;
     if(!ok)continue;
     g.pos|=1<<v.k;if(v.leading&&!(v.type&1))g.l|=1<<v.k;
  }
  return g;
 }
 Sig get(const Datum&d){return get(d.mask,d.n,col(local_row(d.x)[0],d.n));}
};
struct Row {
    Datum d;
    Piece v;
    Sig g;
    Row(const Datum&r,Sig s):d(r),v(row(r,Test(r),2)),g(s){}
};

void run(const char*prefix,const char*frame,const char*third){
    Input A(prefix,frame,third);
    map<int,Cells> M;
    int n=0;
    array<long long,4> counts{};
    for(int j=0;j<int(A.A.size());j++){
        auto&a=A.A[j];
        auto&r=A.L.at(a.pos-1);
        if(mass(r)[5]!=8)continue;
        int e=A.index(j,3);
        if(e<0)continue;
        auto u=A.system(e,j);
        if(exact(u,60)>=7)continue;
        ++n;
        Traits t(r,a,3);
        t.tighten(u);
        auto [it,newbasis]=M.try_emplace(e,A.R.E.at(e));
        auto&W=it->second;
        if(newbasis){
            for(auto m:{20,24,80,144,84,152})
                assert(!W.get(m,4,11).pos);
        }
        for(int i=9;i<=12;i++)u.vanish(i);
        const auto goal=target(t,2);
        vector<Row>K[9];
        XList B(t,2);
        B.begin(u,254,8);
        for(int k:{60,150,84})B.begin(u,k,4);
        B.begin(u,20,2);
        for(auto&d:B.rows){
            if(d.n%4||!d.n)continue;
            bool ok=true;
            for(int l=2;l<6;l++)
                if(d.s==8?abs(d.t[l])!=1:(d.t[l]!=0&&d.t[l]!=2))ok=false;
            if(!ok||!quarterzero120::ratios(d))continue;
            Sig g=W.get(d);
            if(d.s==8&&!(g.pos&20))continue;
            if(g.pos&~32)K[d.s].emplace_back(d,g);
        }
        auto match=[&](const Row&A,const Row&B,const Row*C){
            Piece x=A.v+B.v;
            if(C)x=x+C->v;
            if(x.q!=t.xt[2]||x.h.a!=goal.a||x.h.b!=goal.b)return;
            for(int k=0;k<7;k++){
                auto square=[&](const Row&T){return T.d.s*T.d.x[k]*T.d.x[k];};
                if(square(A)+square(B)+(C?square(*C):0)>t.xn[k])return;
            }
            Sig p=A.g,q=B.g,r=C?C->g:q;
            int used=0;
            for(int i=2;i<6;i++)if(B.d.t[i])used|=1<<label[i];
            for(int k:{2,4})if((p.pos>>k)&1)
                for(int v=1;v<8;v++)if(((q.pos&r.pos)>>v)&1){
                    if(v==5)continue;
                    if(k==2&&v!=2)continue;
                    if(k==4&&!C&&((used>>v)&1))continue;
                    if(!(((p.l>>k)|(q.l>>v)|(r.l>>v))&1))continue;
                    assert(!A.d.x[2]);
                    if(k==4){
                        if(C){
                            assert(v==2&&B.d.n==8&&C->d.n==8);
                            for(auto D:{&B,C})
                                assert(col(local_row(D->d.x)[0],8)==11);
                        }else assert(B.d.mask==150&&v==1);
                    }
                    ++counts[k-2+bool(C)];
                }
        };
        for(auto&x:K[8]){
            for(auto&b:K[4])match(x,b,nullptr);
            for(auto&b:K[2])for(auto&c:K[2])if(&b<=&c)match(x,b,&c);
        }
    }
    assert(n==4264&&M.size()==11);
    cout<<"Real columns "<<n<<" "<<M.size();
    for(auto k:counts)cout<<" "<<k;
    cout<<endl;
}
}
#ifndef OCTMULTIQUARTERREAL_INCLUDE
int main(int argc,char**v){
    assert(argc==4);quarterreal120::run(v[1],v[2],v[3]);
}
#endif
