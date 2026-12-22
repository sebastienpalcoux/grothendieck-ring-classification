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
ll counts[11]{};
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
    bool extra(four120::Space&S,Eql&A){
       auto& st=S.S;
       // gamma/rho^2, determined modulo sixteen after retraction.
       auto c=encode(a);
       auto x=four120::Space::cv(c[0]),y=act(4,four120::Space::cv(c[4]));
       F z=six120::divide(six120::divide(prod(phi,x)+prod(::one-phi,y)));
       assert(res(z)==1);

       auto inv=power(z,95,16);assert(times2(z,inv,16)==::one);
       // The two dyadic rotations on a common stable vector.
       int mask=st.P[3].st&st.P[2].st;
       auto& Z8=st.P[3].get(mask);
       auto& Z4=st.P[2].get(mask);
       vector<pair<F,F>> tests;
       auto make=[](const Mat&m){
          F r{};for(int h=0;h<8;h++){
             Z v=m[h];assert(!v.b&&!v.c&&!v.d);
             r[h]=signed_residue(v.a);
          }
          return r;
       };
       for(int r=0;r<Z8.size();r++){
           auto b=make(Z8[r]),c=make(Z4[r]);
           bool ok=true;
           for(int h=0;h<8;h++){
              if(b[h]%(1<<18)||c[h]%(1<<17))ok=false;
              b[h]/=1<<18;c[h]/=1<<17;
           }
           if(ok)tests.emplace_back(b,c);
       }
       // Evaluate the congruence with denominators 8 and 16.
       auto test=[&](F u){
          for(auto&[p,q]:tests){
             F v{},w{},t=times2(u,u,32);
             for(int h=0;h<8;h++){
                v=v+p[h]*act(h,u);w=w+q[h]*act(h,t);
             }
             if(residue(v,8)!=F{}||residue(w,16)!=F{})return false;
             for(int& x:v)x/=8;
             if(residue(16*times2(v,v,2)-w,32)!=F{})return false;
          }
          return true;
       };

       for(F t:L.Z)if(L.affine(A,t)&&test(times2(t,inv,16)))return true;
       return false;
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
          if(extra(P,A))counts[10]++;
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
   assert(counts[10]==0);
   cout<<"Orders "<<O.size()<<" "<<passed<<endl;
   cout<<"Pair";for(auto m:counts)cout<<" "<<m;cout<<endl;
}
}
int main(){common::run();}
