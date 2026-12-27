// Two primitive sixteenth modes at valuation 13/2 in conductor 120.
// Compile as C++17, assertions enabled. Run in the checks directory.
#define OCTMULTIHIGH_INCLUDE
#include "octmultihigh.cc"

namespace common{
using namespace four120;
pair<int,int> measure(Mat c,int h){
    Z iv[8]{};
    for(int t=0;t<8;t++){assert(PS::sval(c[t])==2);c[t]=c[t].strip(2);iv[t]=c[t].inv();}
    int a=48,w=48;
    for(int u=1;u<8;u++){
      Mat f{};
      for(int g=0;g<8;g++)f[g]=c[g^u]*iv[g];
      Z x=f[0]*4;
      for(int g=0;g<8;g++)if(sign(g,h)>0){
         w=min(w,PS::sval(f[g]-f[0]));
         x=x-f[g];
      }
      a=min(a,PS::sval(x));
    }
    return {w,a};
}
Mat encode(const Spec&a){
    Mat v{};
    F K{};K[7]=32;for(int i=0;i<7;i++){assert(a[off+X12+i]%(D/32)==0);K[i]=a[off+X12+i]/(D/32);}
    for(int h=0;h<2;h++){
       Z u{};
       for(int i=0;i<4;i++){
          int x=inner_product(D0[i+4*h].begin(),D0[i+4*h].end(),K.begin(),0);
          assert(x%8==0);
          u=u+root[i]*(x/8);
       }
       for(int k=0;k<4;k++)v[k+4*h]=u.shift(k);
    }
    return v;
}
using namespace sweep;
using namespace probe;
vector<int> positions(){
    vector<int>s={probe::one,B(2),B(3),B(4),B(5),t,r,v,probe::x,probe::y,B(0),B(1)};
    for(int i:{0,4,3,1,5})s.push_back(probe::X(i));
    for(int i:{0,4,3,1,5})s.push_back(probe::Y(i));
    for(int i=0;i<sizev;i++)if(find(s.begin(),s.end(),i)==s.end())s.push_back(i);
    return s;
}
ll counts[12]{};
struct Search:Mapped{
    const Vac&V;
    const Basis&b;
    const Bounds32&cost;
    Odd&L;
    Images X;
    Spec a{};
    Search(const Vac&vv,const Basis&bb,const Bounds32&cc,Odd&ll):
          Mapped(vv,positions()),V(vv),b(bb),cost(cc),L(ll){
       // In the new coordinates every position after the first 22 is zero.
       for(int k=22;k<sizev;k++){
           VV z{};z[o[k]]=1;add(z);
       }
       T.reduce();
       a[probe::one]=D;
       if(D%step(0)==0)rec(1,0,0);
    }
    Spec original()const{
       Spec u=a;assert(!((D-a[t]+a[v])&1));
       for(int k=0;k<6;k++)u[A(k)]=D-a[B(k)];
       u[t]=(D-a[t]+a[v])/2;
       u[Nk(6)]=D-2*a[t];
       return u;
    }
    void terminal()const{
       // Two mass patterns and the two residues in the one-vector test.
       assert(a[t]==0 && a[B(2)]==D/2 && a[B(5)]==D/2);
       assert(a[B(3)]==0 && a[B(4)]==0);
       assert((a[B(0)]==D/2 && a[B(1)]==0) ||
              (a[B(1)]==D/2 && a[B(0)]==0));
       counts[a[B(0)]?10:11]++;
       const F r2=::basis[3]-3*::x;
       const F r30=prod(2*phi-::one,5*::x-::basis[3]);
       auto allowed=[&](F v,F scale){
          v=residue(v,4);
          for(F w:{r2,r30}){
             F h=times2(scale,w,4);
             if(v==h || v==residue((-1)*h,4))return true;
          }
          return false;
       };
       auto c=encode(a);
       F p=four120::Space::cv(c[0]),q=act(4,four120::Space::cv(c[4]));
       F gamma=prod(phi,p)+prod(::one-phi,q);
       assert(allowed(gamma,::one));
       // This works even before imposing the final affine conditions.
       const F rho2=prod(global120::rho,global120::rho);
       assert(!L.Z.empty());
       for(F z:L.Z)assert(allowed(times2(z,rho2,4),::one+2*::x));
    }
    void rec(int k,int np,int h){
       if(k==5){
          if(np!=2)return;
          counts[0]++;
          if(X.empty())X=imi(b,2);
          int E=0;F m{};
          for(int i=2;i<6;i++)if(a[B(i)]){
              m[label[i]]=8;E|=1<<label[i];
          }
          if(!top120::diag[E].test(X,m))return;
          counts[1]++;
       }
       if(k==10&&!cost.ok(a,1,27))return;
       if(k==12){
          counts[2]++;
          if(!cost.ok(a,2))return;
          int span=1;
          for(int i=0;i<7;i++)if(i<6?a[B(i)]>0:a[t]<D)
             for(int j=0;j<8;j++)if(span>>j&1)span|=1<<(j^label[i]);
          if(span!=255)return;
          Spec u=original();
          for(int i=0;i<6;i++)u[probe::X(i)]=u[probe::Y(i)]=0;
          if(!L.pass(u))return;
          counts[3]++;
       }
       if(k==17){
          counts[4]++;
          auto [w,e]=measure(encode(a),h);
          if(w==10&&e==14)return;
          counts[5]++;
       }
       if(k==22){
          counts[6]++;
          Spec u=original();
          if(!L.pass(u))return;
          counts[7]++;
          Stable s(u,2,V);if(s.run(5,true))return;
          counts[8]++;
          four120::Space P(5,s);
          if(!P.lambda()||!P.gamma())return;
          Eql A=L.H;L.add(A,u);P.beta(A);
          if(!L.ok(A))return;
          counts[9]++;
          terminal();
          return;
       }
       int n=o[k],d=step(k),p=initial(a,k);
       if(p==MM)return;
       if(k<5){
           if(!p)rec(k+1,np,h);
           if(np<2&&D/2%d==p){
              a[n]=D/2;rec(k+1,np+1,h^label[k+1]);a[n]=0;
           }
           return;
       }
       int lo=0,hi=0;
       if(k==5)hi=min(D/2,173*D/top120::cost[4]);
       else if(k==6){hi=min(D-1,D-a[t]);lo=-(D-a[t])/2;}
       else if(k==7){hi=D-a[t];lo=max(2*a[r],-4*a[r])-hi;}
       else if(k==10||k==11)hi=D;
       else{
          if(k==8||(k>=12&&k<17))hi=D-a[B(n-probe::X(0))];
          else hi=a[B(n-probe::Y(0))];
          lo=-hi;
       }
       for(int z=lo+rem2(p-lo,d);z<=hi;z+=d){
          a[n]=z;rec(k+1,np,h);
       }
       a[n]=0;
    }
};
void run(){
   prepare();next120::cuts("octmultinext.txt");six120::C.init();top120::setup();
   Bounds32 cost;
   auto O=basefour::orders(5,2);
   int passed=0;
   for(auto&b:O){
       Odd L(5,2,b);if(!L.ok(L.H))continue;
       passed++;
       Gram G(32,b,basefour::equations(32,2,b));
       Vac V(32,b,G,3,1<<23);
       // At 16 and 32 the coefficient is the diagonal at -1.
       // Its correction at 16 is zero after the vanishing equations.
       lens::last(V,b,5,true);
       Search s(V,b,cost,L);
   }
   assert(counts[9]==counts[10]+counts[11]);
   cout<<"Orders "<<O.size()<<" "<<passed<<endl;
   cout<<"Pair";for(auto m:counts)cout<<" "<<m;cout<<endl;
}
}
int main(){common::run();}
