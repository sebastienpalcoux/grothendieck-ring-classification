// C++17. Use assertions. This continues the valuation-six calculation.
#define OCTMULTIFIVECASE_INCLUDE
#include "octmultifivecase.cc"
// Single primitive mode, of mass one half.
namespace plus120 {
using namespace four120;
using four120::Class;
using four120::Profile;
using six120::C;

struct Single {
   long long count[9]{};
   static constexpr Profile at8={224,128,128,256,0,128,128,256,0,256,0,256,0,-128,192,0,-96};
   static constexpr Profile at24={256,128,128,128,128,256,0,256,0,128,128,256,0,0,256,0,-96};
   Single(){
       // Tag 8 of the preceding calculation.
       Refined R;
       Refined::Tag key={8,at8};
       ll l=R.bound(key,3*S,0,S)/1000-1;
       assert(l>=9400&&l*7<100000);
       Coeff A{},B{};
       int r[7]={50762,60737,116896,68094,98021,117330,196529};
       for(int i=0;i<7;i++){
           A[i]=-((ll(r[i])*r[i]+99)/100);
           B[i]=2000*r[i];
       }
       ll b=7*S-30000*l-12*isqrt(l*(100000-6*l)*1000000LL);
       ll t=554638000;
       ll u=max(b+(t*l+99999)/100000,S+(t+6)/7);
       assert(R.bound(key,1104789000,549206000,t,A,B)>u+3);
       cout<<"Fixed at three lower endpoint "<<l<<endl;
   }
   static bool half_entry(Space& H,const Basis& B,int i){
       Mat y{};Z z=(root[1]-root[3])*2;
       if(i>=4)z=z*root[2];
       for(int g=0;g<8;g++)y[g]=z*sign(label[i],g)*H.S.q0[g];
       if(!H.test(y)||H.S.apply(y,true))return false;
       for(auto a:B)for(int k=0;k<=5;k++){
           if(radical(a)[i+2]%(8<<k))return false;
           a=times2(a,a,2048);
       }
       return true;
   }
   // Require that the third-power residue of beta has just the
   // character of conductor 8.
   static void residue_three(const Class& w){
       auto [m,z]=w;assert(!m);
       assert(radical(z)[4]%8==0);
       auto& p=C.H.at(six120::pack4(global120::normal(z,16)));
       assert(p.size()==1);
       auto r=radical(p.front().first);
       for(int i=0;i<8;i++)assert((r[i]%3!=0)==(i==4));
   }
   // The row consists of the two positions of induction type
   // eight outside induction on which VW_8 has absolute value 2.
   static int test(PS& P,const PS::Col& r){
       int j=-1,mask=0;
       for(int k=0;k<21;k++)if(r[k]){
           mask|=1<<(k%7);
           if(k>=14){assert(j<0);j=k-14;}
       }
       assert((j==0||j==1||j==6)&&PS::size(mask)==2&&abs(r[2])==64);
       auto& L=P.S.L;
       // The vacuum diagonal of V diag(f) V for f=lambda_k.
       for(int k=1;k<8;k++){
           Z s{};for(auto z:L[k])s=s+z;
           if(!(s+Z{8}*sign(label[j],k)-L[k][0]*16).div(64))return 1;
       }
       assert(j==6);
       int h=1;while(sign(label[2]^label[j],h)>0)h++;
       P.X=r;
       auto c=P.eval(0),b=P.eval(1);
       int v=PS::sval(c[0]);
       assert(v==PS::sval(c[h])&&(v==4||v==8));
       // The same diagonal for Gamma at two. Use the entries
       // B_{Z,k}/c_Z for the two positions and for induction.
       Z B[8][10]{};
       for(int k=0;k<8;k++){
           for(int g=0;g<8;g++)
               B[k][g]=P.S.S.P[1].p[k^g].divide(12)*P.S.S.q0[g];
           for(int l=0;l<2;l++){
               int g=l?h:0;
               B[k][8+l]=b[k^g].divide(v/4)*c[g].divide(v/4).inv();
           }
       }
       for(int k=0;k<8;k++)for(int l=0;l<=k;l++){
           Z s{};
           for(int g=0;g<10;g++){
               int t=g==0?-15:g<8?1:4;
               s=s+B[k][g]*B[l][g].bar()*t;
           }
           if(!s.div(64))return 2;
       }
       assert(v==4&&abs(r[20])==4);
       return 3;
   }
   bool exclude(const Basis& B,Odd& L,const Spec& a,Vac& V){
       int n=0,i=-1;
       for(int k=2;k<6;k++)if(a[off+A12+2*k+1]){i=k;n++;}
       if(n!=1)return false;
       assert(i==2||i==4);
       assert(profile(a)==(i==2?at8:at24));
       if(i==4)assert(!a[off+Y12+4]);
       for(int t:a)assert(!(t%(D/16)));
       count[i/2-1]++;
       Eql E=L.H;L.add(E,a);
       Stable H(a,0,V);Space U(4,H);assert(U.lambda()&&U.gamma());
       U.beta(E);assert(L.ok(E));
       assert(!half_entry(U,B,i));
       L.eq(E,{},rad[i+2]*radical_form(i+2),{},16);
       if(i==4){assert(!L.ok(E));return true;}
       if(!L.ok(E))return true;
       auto W=classes(E,L);
       for(auto& w:W)residue_three(w);
       if(W.empty())return true;
       count[2]++;
       int v=100;
       for(int h=1;h<8;h++)for(auto& f:U.L)v=min(v,PS::sval(f[h]-f[0]));
       assert(v<=12);
       PS P(a,4,0,U,B);
       PS::R row{};row[i]=PS::M/32;P.G.add(row);P.G.reduce();
       P.rec(20,0);
       for(auto& r:P.out)if(r[2]){
           count[3]++;
           count[3+test(P,r)]++;
       }
       return true;
   }
   void report(){
       cout<<"Single mode";
       for(int k=0;k<7;k++)cout<<" "<<count[k];
       cout<<endl;
   }
};
}

namespace plus120{
struct Work{
  Single single;
  bool exclude(const Basis& B,Odd& L,const Spec& a,Vac& V){
      if(single.exclude(B,L,a,V))return true;
      return false;
  }
  void report(){single.report();}
};
}

#ifndef OCTMULTIFIVEPLUS_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;long long left=0;
    for(auto& B:c.O){
        auto P=c.search(B);if(P.empty())continue;
        Odd L(4,0,B);
        for(auto& a:P)if(!F.pass(L,a).empty()){
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V))left++;
        }
    }
    c.report();F.report();
    fiveunits::Trace().check(F.single);
    W.report();cout<<"Left "<<left<<endl;
}
#endif
