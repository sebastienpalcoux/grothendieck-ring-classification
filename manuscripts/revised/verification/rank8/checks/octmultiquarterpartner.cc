// A negative partner on the smaller groups. C++17 with assertions.
#define OCTMULTIQUARTERMINUS_INCLUDE
#include "octmultiquarterminus.cc"
namespace quarterpartner120 {
using namespace quarterminus120;
using quarterminus120::Input;
using quarterminus120::first;
using quarterminus120::Low;
using quarterminus120::XList;

struct Half {
    map<pair<int,int>,Banks> banks;
    map<array<int,4>,int> masks;
    int signatures(const Input&A,int id,int e,int m,int n){
        auto[it,fresh]=masks.try_emplace({id,e,m,n},0);
        int&result=it->second;
        if(!fresh)return result;
        Lattice W(64);
        for(auto&r:six120::orbit_order(A.O.at(id)))W.add(r);
        for(auto&r:A.R.E.at(e))W.add(2*r);
        auto&K=banks.try_emplace(pair(id,e),W.a).first->second;
        F pi=power(rho,2,4);
        for(auto&w:K.get(m,n))if(w.c==1){
            F z=times2(w.z,twins120::component(n,0),4);
            z=times2(z,2*phi-::one,4);
            bool ok=true;
            for(int h:{1,2,4})if(times2(z-act(h,z),pi,4)!=F{})ok=false;
            if(ok){assert(w.k);result|=1<<w.k;}
        }
        return result;
    }
};

void run(const char*prefix,const char*frame,const char*third){
    Input A(prefix,frame,third);
    map<int,Negative> negative;
    Half halfrows;
    map<int,array<int,4>> stats;
    for(int j=0;j<int(A.A.size());j++){
        auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
        if(mass(r)[5]!=8)continue;
        int e=A.index(j,3);assert(e>=0);
        auto u=A.system(e,j);Traits t(r,a,3);t.tighten(u);
        for(int i=2;i<6;i++)u.vanish(7+i);
        auto[it,b]=negative.try_emplace(r.id);
        if(b)it->second.half(A.O.at(r.id));
        for(auto&x:it->second.T.A)u.T.add(x);
        for(auto[m,s]:quarterlink120::masks())if((m&16)&&s<=4)
          for(int i=2;i<6;i++)if(m>>label[i]&1){
            XList L(t,i);L.begin(u,m,s);
            for(auto&d:L.rows)if(first(d)==i&&d.n>0&&d.n%4==0){
               auto C=local_row(d.x);bool ok=true;
               for(int g=1;g<8;g++)
                  if(PS::sval(C[g]-C[0]*U(sign(4,g)))<d.n+6)ok=false;
               if(!ok)continue;
               int h=0;for(int k=2;k<6;k++)if(d.t[k])h|=1<<label[k];
               assert(s==4&&__builtin_popcount(h)==2);
               assert((m==60||m==90||m==150||m==240)&&d.n<=12);
               assert((C[0].divide(d.n/4)-Z{1}).div(2));
               auto&count=stats[m];count[d.n/4-1]++;
               int sig=halfrows.signatures(A,r.id,e,m,d.n-4);
               if(sig&h){
                  assert((m==150||m==240)&&d.n>=8);
                  count[3]++;
               }
            }
          }
    }
    for(auto&[m,c]:stats){
       cout<<"Partner "<<m;for(int x:c)cout<<" "<<x;cout<<endl;
    }
}
}
int main(int argc,char**argv){
    assert(argc==4);quarterpartner120::run(argv[1],argv[2],argv[3]);
}
