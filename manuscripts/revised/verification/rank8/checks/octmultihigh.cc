// Highest dyadic levels at q=32, j=2 in the multiquadratic field.
// Compile as C++17 without NDEBUG. Read weights from this directory.
#define OCTMULTIFOUR_INCLUDE
#include "octmultifour.cc"
#define OCTMULTITOP_INCLUDE
#include "octmultitop.cc"

// Coordinate indices in four120::Spec.
namespace probe {
using namespace four120;
constexpr int C=off;
enum index {v=off+Y5,r=off+X5,x=off+X12+2,y=off+Y12+2,t=off+T,one=off+One};
int A(int k){return C+A12+2*k;}
int B(int k){return A(k)+1;}
int X(int k){return C+X12+k;}
int Y(int k){return C+Y12+k;}
void append(vector<int>&o,initializer_list<int>v){o.insert(o.end(),v);}

int Ck(int k){return k==6?off+C5:off+C12+k;}
int Mk(int k){return k==6?off+M5:k<2?-1:hm8+k-2;}
int Nk(int k){return k==6?off+N5:k<2?off+N12+k:hn8+k-2;}
int Dk(int k){assert(k>=2&&k<=5);return off+D8+k-2;}
}

// Replace the a-coefficients by losses, with a further coordinate
// for the mass above the band measured by c.
namespace probe{
using namespace four120;
using namespace top120;
using namespace six120;
int Loss(int i){return i<6?A(i):t;}
constexpr int idx[7]={1,5,2,6,3,7,4};
constexpr int inv[8]={-1,0,2,4,6,1,3,5};
int rest(int i){return Ck(i);}
vector<int> layout(){
   vector<int> order={probe::one};
   for(int i:{2,0,4,3,1,5,6})order.push_back(Loss(i));
   order.push_back(Nk(6));
   for(int i:{0,6,1,4,2,3,5})order.push_back(rest(i));
   append(order,{r,v,x,y});
   for(int i=0;i<6;i++)order.push_back(B(i));
   for(int k:{0,4,3,1,5})append(order,{X(k),Y(k)});
   for(int i=0;i<sizev;i++)if(find(order.begin(),order.end(),i)==order.end())order.push_back(i);
   return order;
}
struct Mapped{
   Tri<sizev>T{MM};
   vector<int> o;int inv[sizev];
   int d0=0;
   void add(VV a){
      VV u{};for(int i=0;i<sizev;i++)u[sizev-1-inv[i]]=a[i];T.add(u);
   }
   void gram(VV u){
      for(int k=0;k<6;k++){u[probe::one]+=u[A(k)];u[B(k)]-=u[A(k)];u[A(k)]=-u[A(k)]+u[rest(k)];u[rest(k)]=-u[rest(k)];}
      assert(!(u[t]&1));
      u[probe::one]+=u[t]/2+u[Nk(6)];
      u[v]+=u[t]/2;u[t]=-(u[t]/2)-2*u[Nk(6)];
      u[Nk(6)]+=u[Ck(6)];u[Ck(6)]=-u[Ck(6)];
      add(u);
   }
   Mapped(const Vac&V,const vector<int>&ord):o(ord){
      assert(o.size()==sizev&&set<int>(o.begin(),o.end()).size()==sizev);
      for(int i=0;i<sizev;i++)inv[o[i]]=i;
      for(auto a:V.Z.A)gram(a);
   }
   int step(int i)const{return MM/T.A[sizev-1-i][sizev-1-i];}
   int initial(const Spec&a,int k)const{
     auto&u=T.A[sizev-1-k];int d=u[sizev-1-k];
     U p=0;for(int i=0;i<k;i++)p-=u[sizev-1-i]*a[o[i]];
     if(p&(d-1))return MM;
     return (p&(MM-1))/d;
   }
};
}

// The last two rotations when the order is exactly 32.
namespace lens{
using namespace probe;
using namespace four120;
constexpr int highmod=8192;
F highunit(){
    int c=1;
    while((1+15ll*c*c)%(4*highmod))c+=4;
    return residue(half(basis[3]-3*::x-c*prod(2*phi-::one,5*::x-basis[3])),highmod);
}
array<Basis,2> highmaps(){
    array<Basis,2> L{};
    F z=highunit();
    F pp[5]={::one};
    for(int i=1;i<=4;i++)pp[i]=times2(pp[i-1],z,highmod);
    assert(pp[4]==residue((-1)*::one,highmod));
    for(int i=0;i<8;i++){
        F a{},b{};
        for(int l=0;l<4;l++){
            a=a+D0[l][i]*pp[l];
            b=b+D0[l+4][i]*pp[l];
        }
        b=act(4,b);
        F h[2]={prod(phi,a)+prod(::one-phi,b),a+b};
        for(int k=0;k<2;k++)for(int r=0;r<8;r++)
            L[k][r][i]=rem2(pairing(basis[r],h[k]),highmod);
    }
    return L;
}

void last(Vac& V,const Basis&B,int lev,bool fifth=true){
    assert(lev==5);
    assert(lev==5&&fifth);
    const int maxlev=5;
    VV U[16][8]{};
    for(int i=0;i<8;i++){
      VV r{};
      r[probe::one]=1;
      if(lev==5){
          if(i<2){r[probe::one]=-1;r[A(i)]=2;r[probe::B(i)]=2;r[Ck(i)]=2;}
          else if(i<6){r[Ck(i)]=-2;}
          else if(i==6){
              // m5=1-u-b-c=1-2u+N-c.
              r[probe::one]=-1;r[t]=8;r[v]=-4;r[Nk(6)]=-2;r[Ck(6)]=2;
          }
      }
      if(i<2)V.add(U[4][i],r,2);
      else if(i<6){V.add(U[2][i],r,2);V.add(U[6][i],r,i<4?-2:2);}
      else U[0][i]=r;
    }
    static auto H=highmaps();
    for(int l=0;l<8;l++){
       for(auto&r:U[l]){VV x{};V.add(x,r,32*256);V.Z.add(x);}
       for(F c:D0){
           VV r{};for(int i=0;i<8;i++)V.add(r,U[l][i],c[i]*16*32);V.Z.add(r);
       }
    }
    for(auto a:B)for(int h=0;h<8;h++){
       F X[6][2]{},b=act(h,a);
       for(int l=0;l<=maxlev;l++){
         for(int r=0;r<2;r++){
            F y{};for(int i=0;i<8;i++)y=y+b[i]*H[r][i];
            X[l][r]=residue(y,8192);
         }
         b=act(5,times2(b,b,8192));
       }
       for(int d=4;d<=maxlev;d++)for(int l=0;l<(1<<(d-1));l++)for(int r=0;r<2;r++){
            VV p{};
            for(int j=0;j<=d;j++){
               int m=1<<max(j-1,0),u=(j<d&&(j==0||!(l&m)))?-1:1;
               F z=X[d-j][r];
               if(j==5){
                   int c=0;
                   if(l==0)c=z[6]+z[7];
                   else if(l==4)c=2*(z[2]+z[3]+z[4]+z[5]);
                   else if(l==8)c=2*(z[0]+z[1]);
                   else if(l==12)c=2*(-z[2]-z[3]+z[4]+z[5]);
                   p[probe::one]+=c*m;
               }else for(int i=0;i<8;i++)V.add(p,j==4?U[l%m][i]:V.K[j][l%m][i],z[i]*u*m*(32>>d));
            }
            V.Z.add(p);
       }
    }
    V.Z.reduce();
}
void restrict(Vac&V,const Basis&basisA,int lev,bool fifth){
   last(V,basisA,lev,fifth);
   for(int k=0;k<17;k++){
       if(lev==5&&(k==0||k==3||k==7))continue;
       VV z{};z[k]=32;V.Z.add(z);
   }
   for(int i=2;i<6;i++){
       VV a{};a[probe::one]=U(-32);
       a[A(i)]=a[B(i)]=a[Ck(i)]=32;
       V.Z.add(a);
   }
   auto L=top120::equations(basisA);
   for(auto u:L.a){
       VV r{};
       for(int k=0;k<7;k++){
          int c=32*u[label[k]];
          {
              if(k<2){r[probe::one]+=c;r[A(k)]-=c;r[B(k)]-=c;r[Ck(k)]-=c;}
              else if(k<6)r[Ck(k)]+=c;
              else{r[probe::one]+=c;r[t]-=4*c;r[v]+=2*c;r[Nk(6)]+=c;r[Ck(6)]-=c;}
          }
       }
       V.Z.add(r);
   }
   V.Z.reduce();
}
}

// Integer lower bounds on the linear forms and the energy.
namespace sweep{
using namespace probe;
using namespace four120;
constexpr int points[]={944,1000,1050,1100,1150,1200,1250,1300,1350,1400,1429};
constexpr ll denom=48ll*D;
struct Line{
    ll start,p,v[4],loss[7],xb,yb,basis[6],diff[6],C[4]{},lim[11],high,low;
    explicit Line(const Cut& c,bool pure){
       Cost a(c);
       start=a.base*D;
       p=a.t;assert(p>=0);
       for(int k=0;k<6;k++){
          ll u=a.c[2*k+1],w=a.c[2*k+2];basis[k]=u;diff[k]=w-u;
          if(k==2){u-=abs(a.kv[0]);w-=abs(a.kv[1]);}
          loss[k]=min(u,w);
       }
       loss[6]=6*min({c.ray[6][0],c.ray[6][1],c.ray[6][2]});
       for(int i=0;i<4;i++)v[i]=a.kv[i];
       v[3]+=a.c[0]/2;
       xb=min<ll>(0,diff[2]);yb=a.c[0]/2;
       for(int i=0;i<11;i++){
          int z=points[i];
          ll b=(i==10?S:(7*S-300000*z-12LL*isqrt(ll(z)*(10000-6*z)*S)));
          lim[i]=denom*((pure?b:0)+3+(i==10?(p+6)/7:(p*z+9999)/10000));
       }
       high=*max_element(lim,lim+11);low=*min_element(lim,lim+11);
    }
    ll val(const Spec&a,int state)const{
       ll r=start;
       if(state>0){
          for(int k=0;k<6;k++)
            r+=(D-a[A(k)])*basis[k]+(state==1?(k!=2?(diff[k]<0?D-a[A(k)]:0):(diff[k]<0?D-a[A(k)]-abs(a[probe::x]):abs(a[probe::y]))):a[B(k)])*diff[k];
          r+=(D-a[t])*yb+a[probe::x]*v[0]+a[probe::y]*v[1]+a[probe::r]*v[2]+a[probe::v]*v[3];
       }else for(int k=0;k<7;k++)r+=(D-a[Loss(k)])*loss[k];
       return r;
    }
    int mask(ll y)const{
       if(y<=low)return 1023;
       if(y>high)return 0;
       int m=0;for(int i=0;i<11;i++)if(y<=lim[i])m|=3<<i;
       return (m>>1)&1023;
    }
};
struct Bounds32{
   vector<Line> V;
   explicit Bounds32(){
      for(auto&c:next120::line)V.emplace_back(c,false);
      ifstream f("octmultitop.txt");assert(f);string s;
      while(getline(f,s)){
         if(s.empty()||s[0]!='P')continue;
         istringstream g(s.substr(1));
         ll u,w,e,a;g>>u>>w>>e;
         Coeff A{},B{};
         for(int i=0;i<7;i++){
             g>>a;a=(a+50)/100;
             A[i]=-a*a;B[i]=20000*a;
         }
         V.emplace_back(Cut(100*u,100*w,100*e,0,A,B),true);
      }
      for(auto&c:next120::plane)V.emplace_back(c,true);
      ifstream h("octmultihigh.txt");assert(h);
      ll x,y,t,a;int rows=0;
      while(h>>x>>y>>t){
         assert(max({abs(x),abs(y),abs(t)})<=150000000);
         Coeff A{},B{};
         for(int i=0;i<7;i++){
             assert(h>>a);assert(abs(a)<=50000);
             A[i]=-a*a;B[i]=20000*a;
         }
         V.emplace_back(Cut(100*x,100*y,100*t,0,A,B),true);
         rows++;
      }
      assert(h.eof()&&rows==38);
   }
   bool ok(const Spec&a,int state,int count=1000)const{
      int h=1023;
      for(auto& z:V){
         if(!count--)break;
         h&=z.mask(z.val(a,state));if(!h)return false;
      }
      return true;
   }
};
using Images=top120::Images;
Images imi(Basis A,int j){
    using namespace six120;
    auto w=orbit_order(A);
    for(auto&a:w)a=2*a;
    auto V=kernel(w,255);
    Slice S(strip(V,j),j);
    Data d(j,16);
    Images out;
    set<F> seen;
    S.each([&](F b){
        if(!six120::C.good(b,j,true))return false;
        b=residue(b,16);
        if(!seen.insert(normal(b,16)).second)return false;
        F inv=power(b,95,16);assert(mul(inv,b,16)==::one);
        Lattice L(16);
        for(auto t:d.translates(b)){
           L.add(mul(t,inv,16));
        }
        while(true){
            auto B=L.a;
            for(auto z:B)for(auto w:B)L.add(mul(z,w,16));
            if(B==L.a)break;
        }
        out.insert(L.a);
        return false;
    });
    return out;
}
}

// First project onto four parameters, losses and the mass coordinates.
namespace sweep{
using Parameters=array<int,12>;
vector<int> layout_first(){
   vector<int> a={probe::one,r,v,probe::x,probe::y};
   for(int i:{6,2,0,4,3,1,5})a.push_back(Loss(i));
   for(int i:{2,0,4,3,1,5})a.push_back(B(i));
   a.push_back(Nk(6));
   for(int i:{0,6,1,4,2,3,5})a.push_back(rest(i));
   for(int i=0;i<sizev;i++)if(find(a.begin(),a.end(),i)==a.end())a.push_back(i);
   return a;
}
struct Projection:Mapped{
   int lev;
   Spec a{};
   ll ct[80]{},ok[80]{};
   const Bounds32& cost;
   Odd L;
   map<int,bool> support;
   vector<Spec> pass;
   vector<Parameters> total;
   int mt[7];
   Spec lift(){
      auto u=a;
      for(int k=0;k<6;k++){
          u[A(k)]=D-a[A(k)]-a[B(k)];
          u[rest(k)]=a[A(k)]-a[rest(k)];
      }
      u[t]=(D-a[t]+a[v])/2;
      u[Nk(6)]=D-2*a[t]+a[Nk(6)];
      u[rest(6)]=a[Nk(6)]-a[rest(6)];
      return u;
   }
   bool odd(Spec a){
       int key=0,span=1;
       for(int k=0;k<6;k++){
          a[probe::X(k)]=a[Y(k)]=0;
          if(!a[A(k)])key|=1<<(2*k);
          if(!a[B(k)])key|=2<<(2*k);
          else for(int u=0;u<8;u++)if(span>>u&1)span|=1<<(u^label[k]);
       }
       if(2*a[t]-a[v]>0)for(int u=0;u<8;u++)if(span>>u&1)span|=1<<(u^4);
       if(span!=255)return false;
       if(a[v]==D){key|=4096;if(2*a[r]==-D)key|=8192;}
       auto[it,z]=support.emplace(key,false);
       if(z)it->second=L.pass(a);
       return it->second;
   }
   Projection(int j,const Vac&V,const Basis&b,const Bounds32&cost,int lev):Mapped(V,layout_first()),lev(lev),cost(cost),L(5,j,b){
      T.reduce();
   }
   Parameters q{};
   int tops=0,mid=0,loss=0,late=0;ll cand=0;
   void search(const Basis&b,int j){
      a[probe::one]=D;
      if(D%step(0))return;
      Lists T(b);
      Images X;
      for(auto n:T.all){
         int e=0;
         for(int k=0;k<8;k++)if(n[k])e|=1<<k;
         for(int k=0;k<7;k++)a[Loss(k)]=mt[k]=n[label[k]]*(D/16);
         tops++;
         if(!cost.ok(a,0))continue;
         mid++;
         if(X.empty())X=imi(b,j);
         if(!top120::diag[e].test(X,n))continue;
         for(int i=0;i<8;i++)q[i]=n[i];
         loss++;enter(1);

      }
   }
   void enter(int k){
       if(k==5){
           cand++;
           for(int i=0;i<7;i++)a[Loss(i)]=mt[i];
           if(!cost.ok(a,1))return;
           late++;
           rec(5,0);return;
       }
       int n=o[k],d=step(k),p=initial(a,k);if(p==MM)return;
       int lo=0,hi=0;
       if(k==1){hi=min(D-1,D-mt[6]);lo=-(D-mt[6])/2;}
       if(k==2){hi=D-mt[6];lo=max(2*a[r],-4*a[r])-hi;}
       if(k==3){hi=D-mt[2];lo=-hi;}
       if(k==4){hi=D-mt[2]-abs(a[probe::x]);lo=-hi;}
       for(int val=lo+rem2(p-lo,d);val<=hi;val+=d){
           assert(val%(D/16)==0);
           q[k+7]=val/(D/16);
           a[n]=val;enter(k+1);
       }
   }
   void rec(int k,int w){
      ++ct[k];
      if(k==12&&!cost.ok(a,1))return;
      if(k>12&&k<18){
          int h=1023;
          for(auto& z:cost.V){
              ll g=z.val(a,1);
              for(int u=12;u<k;u++){
                 int i=(o[u]-B(0))/2;
                 int lo=i==2?abs(a[probe::y]):0,hi=D-a[A(i)]-(i==2?abs(a[probe::x]):0);
                 g+=(a[o[u]]-(z.diff[i]<0?hi:lo))*z.diff[i];
              }
              h&=z.mask(g);if(!h)return;
          }
      }
      if(k==18){
          if(!cost.ok(a,2))return;
          auto u=lift();if(!odd(u))return;
      }
      if(k==26){
         ok[k]++;total.push_back(q);pass.push_back(lift());return;
      }
      ok[k]++;
      int n=o[k],s=step(k),p=initial(a,k);if(p==MM)return;
      int l=0,h=0,c=0;
      if(k<12){
          int i=n==t?6:(n-A(0))/2;
          c=top120::cost[idx[i]];l=mt[i];
          h=min(D,(173*D-w)/c);
          if(lev==5&&2<=i&&i<6)h=min(h,mt[i]);
          if(i==6)h=min(h,D+a[v]-2*max({a[r],-2*a[r],a[v]}));
          if(i==2)h=min(h,D-abs(a[probe::x])-abs(a[probe::y]));
      }else if(k<18){
          int i=(n-B(0))/2;
          if(i==2)l=abs(a[probe::y]);
          h=D-a[A(i)]-(i==2?abs(a[probe::x]):0);
      }else if(k==18)h=a[t],l=mt[6];
      else{
         int i=n==Ck(6)?6:n-Ck(0);
         l=mt[i];h=i<6?a[A(i)]:a[Nk(6)];
         if(lev==5){
            if(2<=i&&i<6)l=h=0;
            else h=min(h,l);
         }
      }
      for(int e=l+rem2(p-l,s);e<=h;e+=s){
         a[n]=e;rec(k+1,w+c*e);
      }
   }
};
}

// Restore the higher coefficients and the signed coordinates.
namespace sweep{
vector<int> reorder(){
   vector<int> s=layout();s.resize(26);
   append(s,{Nk(0),Nk(1),Mk(6)});for(int i=0;i<17;i++)s.push_back(i);
   for(int k:{2,4,3,5})append(s,{Dk(k),Mk(k),Nk(k)});
   for(int k:{0,4,3,1,5})s.push_back(probe::X(k));
   for(int k:{0,4,3,1,5})s.push_back(probe::Y(k));
   for(int i=0;i<sizev;i++)if(find(s.begin(),s.end(),i)==s.end())s.push_back(i);
   assert(s.size()==sizev&&set<int>(s.begin(),s.end()).size()==sizev);
   return s;
}
struct Restore:Mapped{
   Parameters m;Odd& O;
   int lev;
   ll ct[69]{};
   int passed[12]={};
   const Vac& W;int ej;
   Spec a{};
   explicit Restore(Projection&S,const Vac&V,int j):Mapped(V,reorder()),O(S.L),lev(S.lev),W(V),ej(j){
      T.reduce();
      int j0=0;for(auto u:S.pass){m=S.total[j0++];
          a=u;
          for(int k=0;k<6;k++)a[A(k)]=D-u[A(k)]-u[B(k)];
          a[t]=D-2*u[t]+u[v];
          a[Nk(6)]=u[Nk(6)]-D+2*a[t];
          for(int i=0;i<7;i++)a[rest(i)]=(i==6?a[Nk(6)]:a[A(i)])-u[rest(i)];
          rec(26);
      }
   }
   void rec(int k){
      ++ct[k];
      if(k==68){
           auto u=a;
           for(int i=0;i<6;i++){
              u[A(i)]=D-a[A(i)]-a[B(i)];
              u[rest(i)]=a[A(i)]-a[rest(i)];
           }
           u[t]=(D-a[t]+a[v])/2;
           u[Nk(6)]=D-2*a[t]+a[Nk(6)];
           u[rest(6)]=a[Nk(6)]-a[rest(6)];
           for(auto&row:W.Z.A){
              U c=0;for(int i=0;i<sizev;i++)c+=row[i]*u[i];
              assert(!(c&(MM-1)));
           }
           Stable stab(u,ej,W);
           four120::Mat z{};z[0].a=4*D;
           for(int i=1;i<8;i++)if(m[i]){
              for(int h=0;h<8;h++)z[h].a-=m[i]*sign(i,h)*(D/16);
           }
           for(int h=0;h<8;h+=2)swap(z[h],z[h+1]);
           stab.P[4]=Phase{};stab.P[4].init(z);stab.P[4].finish();stab.known=lev==5;stab.top=true;
           int k=stab.run(5,true);
           if(!k){
              auto H=O.H;O.add(H,u);
              if(!O.ok(H))k=8;
              else{
                 four120::Space b(5,stab);
                 if(!b.lambda())k=9;
                 else if(!b.gamma())k=10;
                 else {b.beta(H);if(!O.ok(H))k=11;}
              }
           }
           passed[k]++;
           return;
      }
      int n=o[k],l=0,h=0;
      if(k<28)h=2*(a[A(k-26)]-a[rest(k-26)]),l=-h;
      else if(k==28)h=a[Nk(6)]-a[rest(6)],l=-h;
      else if(k<38){
          int j=(k-29)/3;
          h=j==2?a[rest(6)]:2*a[rest(j)];
          for(int i=0;i<(k-29)%3;i++)h-=abs(a[n-1-i]);
          l=-h;
      }else if(k<46){int i=2+(k-38)/2;h=2*a[rest(i)];l=-h;}
      else if(k<58){
         int j=(k-46)%3,i=o[k-j]-off-D8+2;
         int u=a[A(i)]-a[rest(i)];
         if(!j)h=u,l=-u;
         else if(j==1)h=2*u,l=-h;
         else{
            int m=a[Mk(i)],d=a[Dk(i)];
            l=max(-m-2*(u+d),m-2*(u-d));h=min(-m+2*(u+d),m+2*(u-d));
         }
      }else if(k<63){int i=n-probe::X(0);h=D-a[A(i)]-a[B(i)];l=-h;}
      else {int i=n-Y(0);h=a[B(i)];l=-h;}
      int d=step(k),p=initial(a,k);
      if(p==MM)return;
      for(int w=l+rem2(p-l,d);w<=h;w+=d){a[n]=w;rec(k+1);}
   }
};
}
namespace sweep{
struct Count{
   ll totals[12]={};
   ll rejected[12]={};
   int orders=0;
   void add(const Projection&L,const Restore&R){
      totals[0]+=L.tops;totals[1]+=L.mid;totals[2]+=L.loss;
      totals[3]+=L.cand;totals[4]+=L.late;totals[5]+=L.ok[12];
      totals[6]+=L.ok[18];totals[7]+=L.ok[26];totals[8]+=R.ct[68];
      if(R.ct[68])orders++;
      for(int i=0;i<12;i++)rejected[i]+=R.passed[i];
   }
   void show(int lev){
      cout<<"Height "<<lev<<" projections";
      for(int i=0;i<=8;i++)cout<<" "<<totals[i];
      cout<<" orders "<<orders<<endl;
      cout<<"Character tests";
      for(int i=0;i<12;i++)cout<<" "<<rejected[i];
      cout<<endl;
   }
};
void run(int j){
   prepare();next120::cuts("octmultinext.txt");six120::C.init();top120::setup();
   Bounds32 cost;
   auto O=basefour::orders(5,j);int keep=0;
   cout<<"Local orders "<<O.size()<<endl;
   Count count[2];
   for(auto&b:O){
       Odd mask(5,j,b);if(!mask.ok(mask.H))continue;
       ++keep;
       Gram G(32,b,basefour::equations(32,j,b));
       Vac V(32,b,G,3,1<<23);
       for(int lev:{6,5}){
          if(lev==5)lens::restrict(V,b,5,true);
          Projection L(j,V,b,cost,lev);
          L.search(b,j);
          Restore R(L,V,j);
          count[lev-5].add(L,R);
          assert(!R.passed[0]);
       }
   }
   cout<<"Odd projections "<<keep<<endl;
   for(int i=0;i<2;i++){count[i].show(i+5);assert(!count[i].rejected[0]);}
}
}
#ifndef OCTMULTIHIGH_INCLUDE
int main(){sweep::run(2);}
#endif
