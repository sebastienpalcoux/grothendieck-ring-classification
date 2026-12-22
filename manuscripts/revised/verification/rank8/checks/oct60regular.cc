// The repeated pure orbit at conductor sixty. Include after oct60angle.cc.
#ifndef OCT60_REGULAR_EXTRA
#define OCT60_ANGLE_EXTRA
#define OCT60_FURTHER
#include "oct60gram.cc"
#include "oct60angle.cc"
#endif
namespace regular60 {
using namespace gg;
struct Sample {
    Basis q2,b;
    explicit Sample(F q){
        for(int g=0;g<8;g++){
            F a=expand(q,G[g]);
            q2[g]=a*a; b[g]=expand(a,G[7]);
        }
    }
};
// Normalize odd rational scalings modulo sixteen.
F normalize(F a) {
    int j=0;while(j<8&&a[j]%2==0)j++;
    assert(j<8);
    a=invodd(a[j])*a;
    for(int& x:a)x=rem(x,16);
    return a;
}
vector<Sample> samples(){
    const Basis gen={phi, F{0,-1}, F{0,-7,0,14,0,-7,0,1},
                  F{-1,-7,0,14,0,-7,0,1}, F{-2,1,9,0,-6,0,1},
                  F{-1,8,0,-14,0,7,0,-1}, F{-1,4,0,-13,0,7,0,-1},phi+2*one};
    F e={4,-13,-4,34,2,-20,0,3};
    set<F> seen;
    vector<F> work{normalize(e)};seen.insert(work[0]);
    for(int j=0;j<8;j++){
        F a=j==7?gen[j]:gen[j]*gen[j];
        for(size_t k=0;k<work.size();k++){
           F v=normalize(work[k]*a);
           if(seen.insert(v).second)work.push_back(v);
        }
    }
    vector<Sample> out;
    for(F q:work){
        if(residue(q)!=one||rem(dot(q,tr),32)||rem(dot(q*phi,tr),32)!=16)continue;
        F t=inverse(q);
        bool ok=true;
        for(auto& g:G)for(auto& h:G)
            if(rem(dot(expand(q,g)*expand(q,h)*t,tr),32))ok=false;
        if(ok)out.emplace_back(q);
    }
    assert(out.size()==512);
    return out;
}
bool test(const Regular&w){
    static const auto data=samples();
    // Test F_1(beta^2)-F_2(kappa^{-1}beta) on the induction outputs.
    Ga r[8][8],t[8][8];
    for(int i=0;i<8;i++)for(int g:{0,1,4,5}){
        Ga c=w.a[0][g];
        if(!w.a[1][dd[i][g]].zero(2))return false;
        Ga f=(c.inv()*rem(invodd(c.norm()),64)).red(64);
        r[i][g]=(w.a[0][dd[i][g]]*(f*f).red(64)).red(64);
        t[i][g]=(w.a[1][dd[i][g]]*f).red(64);
    }
    for(auto& a:data){
        bool fail=false;
        for(int i=0;i<8;i++){
           F u=(-16*angle60::eta(i))*one,v{};
           for(int g:{0,1,4,5}){
              u=u+r[i][g].a*a.q2[g]-t[i][g].a*a.b[g];
              v=v+r[i][g].b*a.q2[g]-t[i][g].b*a.b[g];
           }
           F x=u+s*v;
           for(int k=0;k<8;k++)if(rem(x[k],64)||rem(v[k],32))fail=true;
           if(fail)break;
        }
        if(!fail)return false;
    }
    return true;
}
bool pure(const Z&z){
    if(z[R+1]||z[V+1]!=P)return false;
    if(z[V]!=P&&!(z[V]==0&&z[T]==P/2&&z[R]==P/2))return false;
    static map<Vec<10>,bool> memo;
    Vec<10> key;copy_n(z.begin()+R,10,key.begin());
    auto [it,first]=memo.emplace(key,false);
    if(first){
       Regular w;
       it->second=w.setup(z,5)&&test(w);
    }
    return it->second;
}
int status(const angle60::Engine&e,const Z&z){
    if(z[V+1]!=P||z[R+1]||(z[V]!=P&&z[V]))return 0;
    return e.status(z,pure(z)?2:1);
}
bool accept(const Basis&H,const Z&z){
    if(z[V+1]!=P||z[R+1]||(z[V]!=P&&z[V]))return true;
    static Basis last=H;
    static angle60::Engine current(H);
    if(H!=last){current=angle60::Engine(H);last=H;}
    return status(current,z)==0;
}
}
#ifndef OCT60_REGULAR_EXTRA
int main(){
    gg::setupstable();gg::field();
    int count;
    while(cin>>count){
       Basis H;for(auto&w:H)for(int&x:w)cin>>x;
       angle60::Engine e(H);
       for(int i=0;i<count;i++){
          gg::Z z{};z[gg::X]=gg::P;
          for(int j=5;j<30;j++)cin>>z[j];assert(cin);
          cout<<regular60::status(e,z)<<" ";
       }
       cout<<"\n";
    }
}
#endif
