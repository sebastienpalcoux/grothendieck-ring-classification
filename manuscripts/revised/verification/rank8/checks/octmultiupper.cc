// Highest levels at q=32, j=0. Verify with C++17 and assertions enabled.
#define OCTMULTIHIGH_INCLUDE
#include "octmultihigh.cc"
namespace probe {
using four120::Space;
struct RP{
 static bool closed(const Lattice&R){
   for(int i=0;i<8;i++)for(int k=0;k<=i;k++)if(!R.contains(times2(R.a[i],R.a[k],R.q)))return false;
   return true;
 }
};
Lattice orth(const Lattice& L){
 int m=L.q;Lattice H(m);
 for(int k=0;k<8;k++){
   F c{};
   for(int i=k;i>=0;i--){
     ll z=i==k?m:0;
     for(int j=i+1;j<=k;j++)z-=ll(c[j])*L.a[i][j];
     assert(!(z%L.a[i][i]));c[i]=rem2(z/L.a[i][i],m);
   }
   H.add(c);
 }
 assert(H.length()+L.length()==8*ord2(m));return H;
}
}
namespace central{
using namespace sweep;
using namespace four120;
using namespace six120;
using namespace top120;
using namespace probe;
static constexpr int Q0=32;
Lattice orth0(const Lattice&L){return probe::orth(L);}
Lattice allowed(F a){
    // Preimage in O of the final diagonal condition.
    int E=0,u=64;F t{};
    for(int i=1;i<8;i++){
       if(a[i])E|=1<<i;
       for(int g=0;g<8;g++)t[g]+=a[i]*sign(g,i);
    }
    if(!E){Lattice R(Q0);for(auto z:basis)R.add(z);return R;}
    for(auto z:t)u=gcd(u,z);
    for(auto& z:t)z/=u;
    int d=min(16,64/u);
    auto&h=top120::diag[E];if(h.H.empty())h.init(E);
    constexpr int den=top120::Diagonal::den;
    Tri<72> T(den);
    for(int i=0;i<64;i++){
        auto&r=h.H[i];
        copy_n(r.begin(),64,T.A[i].begin());
    }
    for(int i=0;i<8;i++){
        RowU<72> r{};r[64+i]=1;
        for(int g=0;g<8;g++){
           auto b=basis[i]+act(g,basis[i]);
           for(int j=0;j<8;j++)r[8*g+j]=uint32_t(b[j])*t[g]*(den/d);
        }
        T.add(r);
    }
    Lattice R(Q0);
    for(int i=64;i<72;i++){
        F z{};for(int j=0;j<8;j++)z[j]=T.A[i][64+j]&(Q0-1);
        assert(h.test(z,t,d));R.add(z);
    }
    assert(R.contains(::one));return R;
}
Lattice cached(F a){
    static map<F,Lattice> memo;
    auto it=memo.find(a);if(it==memo.end())it=memo.emplace(a,allowed(a)).first;
    return it->second;
}
Basis extend(Basis W,Lattice R,F ib){
    // W ← W + β^{-1} R^⊥. ib modulo 32.
    Lattice Y(Q0);
    for(auto z:R.a){
         F u{};for(int i=0;i<8;i++)u[i]=rem2(pairing(z,basis[i]),Q0);Y.add(u);
    }
    auto D=orth0(Y);
    Lattice V(Q0);
    for(auto z:W)V.add(z);
    for(auto z:D.a)V.add(times2(ib,z,Q0));
    return V.a;
}
}
namespace gp{
using namespace central;
using namespace four120;
const int pm=1024;
// Integral dimensions on the stable induction vectors.
struct GTest{
    using Fam=array<F,8>;
    struct T{Fam a,b;};
    vector<T> P;
    Lattice H{pm};
    static F eval(const Fam&a,F x){
       F v{};for(int i=0;i<8;i++)v=v+x[i]*a[i];return residue(v,2*pm);
    }
    static Fam coeff(const Mat&r){
       Fam A{};
       for(int i=0;i<8;i++){
          auto z=r[i].divide(11);
          if(!((z.b|z.c|z.d)%(2*pm))){
             if(z.a%(2*pm))for(int l=0;l<8;l++)A[l]=A[l]+int(z.a%(2*pm))*autom[i][l];
          }else{
             F y=residue(four120::Space::cv(z),2*pm);for(int l=0;l<8;l++)A[l]=A[l]+prod(y,autom[i][l]);
          }
       }
       for(auto&x:A)x=residue(x,2*pm);
       return A;
    }
    void add(const Fam&A){
       for(int l=0;l<8;l++){
          F r{};for(int i=0;i<8;i++)r[i]=A[i][l];
          H.add(r);
       }
    }
    explicit GTest(Stable&S,F top,int low,int lev){
       if(lev>=5){
          Mat z{};
          for(int i=0;i<8;i++)for(int k=1;k<8;k++)z[i^1].a-=U(sign(i,k)*top[k]*(D/16));
          z[1].a+=4*D;
          S.P[4]=Phase{};S.P[4].init(z);S.P[4].finish();S.known=S.top=true;
       }
       for(int t=low;t<=4;t++){
          for(auto&r:S.P[t].get(S.P[t].st))add(coeff(r));
          if(t==low||(t==4&&lev>=6))continue;
          int st=S.P[t].st&S.P[t-1].st;
          auto& A=S.P[t].get(st);
          auto& B=S.P[t-1].get(st);
          for(int i=0;i<A.size();i++)P.push_back({coeff(A[i]),coeff(B[i])});
       }
       // all translates
       auto V=H.a;
       for(int g=1;g<8;g++)for(auto r:V){
          F x{};for(int i=0;i<8;i++)for(int j=0;j<8;j++)x[i]+=r[j]*autom[g][i][j];
          H.add(x);
       }
    }
    Lattice parity(Lattice A)const{
       if(!RP::closed(A))return A;
       Lattice H(2);
       for(auto&[T,U]:P){
          F cols[8]{};
          for(int i=0;i<8;i++){
             auto x=A.a[i];
             F z=eval(T,x);for(auto&v:z){assert(!(v%pm));v/=pm;}
             F r=eval(U,times2(x,x,2*pm));
             F s=residue(r-pm*prod(z,z),2*pm);
             for(int l=0;l<8;l++){assert(!(s[l]%pm));cols[l][i]=s[l]/pm;}
          }
          for(auto v:cols)H.add(v);
       }
       auto Y=orth(H);
       Lattice W(pm);
       for(auto r:Y.a){F x{};for(int i=0;i<8;i++)x=x+r[i]*A.a[i];W.add(x);}
       for(auto r:A.a)W.add(2*r);
       auto D=orth(W);
       auto V=D.a;
       for(int g=1;g<8;g++)for(auto r:V){
           F x{};for(int i=0;i<8;i++)for(int j=0;j<8;j++)x[i]+=r[j]*autom[g][i][j];
           D.add(x);
       }
       return orth(D);
    }
};
Lattice raised(Lattice A){
    int s=pm/A.q;Lattice L(pm);
    for(auto v:A.a)L.add(s*v);return L;
}
struct Context{
   Lattice T{pm};
   map<Basis,Lattice> H;
   Context(Basis A){
      auto b=orbit_order(A);
      for(auto& x:b)x=2*x;
      auto L=kernel(b,255);
      F z{};for(auto w:L)if(res(w)==1){z=w;break;}
      assert(z!=F{});
      z=power(residue(z,32),191,32);
      Lattice R(32);
      for(auto w:L)R.add(times2(w,z,32));
      T=raised(orth(R));
   }
   Lattice reduce(F top){
      auto m=cached(top);
      auto[it,k]=H.emplace(m.a,T);
      if(k)for(auto v:orth(m).a)it->second.add((pm/32)*v);
      return it->second;
   }
};
}
namespace gp{
using Sig=array<int,17>;
Sig sig(const Spec&a){
    Sig u{};for(int i=0;i<6;i++){u[2*i]=a[A(i)];u[2*i+1]=a[B(i)];}
    u[12]=a[probe::x];u[13]=a[probe::y];u[14]=a[r];u[15]=a[probe::v];u[16]=a[probe::t];return u;
}
// The two unramified coefficients of the Weyl column.
struct Project{
    Basis H[2];
    Project(){
       auto z=basefour::unit();
       for(int i=0;i<8;i++){
           F a{},b{},x=::one;
           for(int l=0;l<4;l++){
              a=a+D0[l][i]*x;
              b=b+D0[l+4][i]*x;
              x=times2(x,z,256);
           }
           b=act(4,b);
           H[0][i]=residue(prod(phi,a)+prod(::one-phi,b),256);
           H[1][i]=residue(a+b,256);
       }
    }
    F get(const Spec&a,int l)const{
       auto&z=H[l];F w=32*z[7];
       for(int k=0;k<7;k++){int h=a[probe::X(k)];assert(!(h%(D/32)));w=w+(h/(D/32))*z[k];}
       for(int&i:w){assert(i%8==0);i=(i/8)&31;}
       return w;
    }
};
struct Element{
   Lattice Y{16};
   Eql A{m0};
};
// Early projection to the possible translates of the central order.
struct Gather{
    Project p;F fixed;
    int lev;const Vac&V;Odd&L;
    Context T;
    long long ct[20]{};
    map<Basis,vector<Element>> bank;
    vector<F> beta;
    const vector<Element>& clients(Lattice R){
       auto[it,fresh]=bank.try_emplace(R.a);auto&U=it->second;
       if(!fresh)return U;
       set<Basis> done;
       for(auto z:beta){
           F inv=power(z,95,16);
           bool ok=true;
           for(int g=1;g<8;g++)if(!R.contains(times2(inv,act(g,z),16))){ok=false;break;}
           if(!ok)continue;
           Element Y;Y.A=L.H;for(auto x:R.a)Y.Y.add(times2(z,x,16));
           if(!done.insert(Y.Y.a).second)continue;
           for(auto r:orth(Y.Y).a){
               RowU<33> f{};for(int i=0;i<8;i++)f[16+i]=r[i]*(m0/16);Y.A.add(f);
           }
           if(L.ok(Y.A))U.push_back(Y);
       }
       return U;
    }
    const vector<Element>* U=nullptr; vector<const Element*> cur;
    Lattice R{pm};
    bool hidden(Spec a){
       Stable S(a,0,V);
       auto top=fixed;
       GTest g(S,top,2,lev);
       auto B=T.reduce(top);for(auto w:B.a)g.H.add(w);
       auto C=orth(g.H);
       R=g.parity(C);
       assert(R.contains(::one));
       Lattice X(16);for(auto w:R.a)X.add(w);
       U=&clients(X);
       return !U->empty();
    }
    bool xrow(const Spec&a){
       F u=p.get(a,0),v=p.get(a,1);
       assert(res(u)==1);
       cur.clear(); for(auto& z:*U)if(z.Y.contains(u)&&z.Y.contains(v))cur.push_back(&z);return !cur.empty();
    }
    bool final(const Spec&a){ for(auto x:cur)if(single(a,*x))return true;return false;}
    bool single(const Spec&a,const Element&cur){
       Eql E=cur.A;
       L.add(E,a);if(!L.ok(E))return false;
       ct[4]++;
       Stable S(a,0,V);
       if(lev>=5){
          auto top=fixed;
          Mat z{};
          for(int i=0;i<8;i++)for(int k=1;k<8;k++)z[i^1].a-=uint32_t(sign(i,k)*top[k]*(D/16));
          z[1].a+=4*D;S.P[4]=Phase{};S.P[4].init(z);S.P[4].finish();S.top=true;S.known=lev==5;
       }
       int f=S.run(5,true);if(f){ct[10+f]++;return false;}
       ct[5]++;
       four120::Space M(5,S);if(!M.lambda()||!M.gamma())return false;
       ct[6]++;
       M.beta(E);if(!L.ok(E))return false;
       ct[7]++;
       return true;
    }
    Gather(int lev,Basis b,const Vac&V,Odd&L):lev(lev),V(V),L(L),T(b){
       set<F>seen;for(auto u:L.Z){
           if(!L.affine(L.H,u))continue;
           F z=normal(u,16);
           if(!seen.insert(z).second)continue;
           beta.push_back(z);
       }
    }
};
}
namespace gp{
// Same triangular restoration as octmultihigh.cc, with earlier tests.
struct R6:Mapped{
    Gather&G;
    F top;int lev;
    Spec a{};
    F lim{};
    vector<Spec> rows;
    ll ct[69]{};
    R6(Gather&G,const Vac&V,F top,int lev):Mapped(V,sweep::reorder()),G(G),top(top),lev(lev){
       T.reduce();
       G.fixed=top;
    }
    Spec lift()const{
        auto u=a;
        for(int i=0;i<6;i++){u[A(i)]=D-a[A(i)]-a[B(i)];u[rest(i)]=a[A(i)]-a[rest(i)];}
        u[t]=(D-a[t]+a[v])/2;
        u[Nk(6)]=D-2*a[t]+a[Nk(6)];
        u[rest(6)]=a[Nk(6)]-a[rest(6)];return u;
    }
    void enter(Spec u){
       a=u;
       for(int k=0;k<6;k++)a[A(k)]=D-u[A(k)]-u[B(k)];
       a[t]=D-2*u[t]+u[v];a[Nk(6)]=u[Nk(6)]-D+2*a[t];
       for(int i=0;i<7;i++){
          a[rest(i)]=(i==6?a[Nk(6)]:a[A(i)])-u[rest(i)];
          lim[i]=a[rest(i)];
       }
       for(int i=0;i<26;i++)if(initial(a,i)==MM||(a[o[i]]-initial(a,i))%step(i))return;
       rec(26);
    }
    void rec(int k){
       ++ct[k];
       if(k==58&&!G.hidden(lift()))return;
       if(k==63&&!G.xrow(a))return;
       if(k==68){auto u=lift();if(G.final(u))rows.push_back(u);return;}
       int n=o[k],l=0,h=0;
       if(k<28)h=2*(a[A(k-26)]-a[rest(k-26)]),l=-h;
       else if(k==28)h=a[Nk(6)]-a[rest(6)],l=-h;
       else if(k<38){
          int j=(k-29)/3;
          int i=j==2?6:j;
          h=lim[i];
          h*=i==6?1:2;
          for(int r=0;r<(k-29)%3;r++)
                h-=abs(a[n-1-r]);
          l=-h;
       }else if(k<46){
          int i=2+(k-38)/2;
          int e=lim[i];
          h=2*e;l=-h;
       }else if(k<58){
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
       int d=step(k),p=initial(a,k);if(p==MM)return;
       for(int w=l+rem2(p-l,d);w<=h;w+=d){a[n]=w;rec(k+1);}
    }
};
}
namespace gp {
using namespace sweep;
void addweights(Bounds32&cost){
    ll x,y,t,a;int rows=0;
    ifstream h("octmultiupper.txt");assert(h);
    while(h>>x>>y>>t){
       assert(max({abs(x),abs(y),abs(t)})<=150000000);
       Coeff A{},B{};
       for(int i=0;i<7;i++){
           assert(h>>a);assert(abs(a)<=50000);
           A[i]=-a*a;B[i]=20000*a;
       }
       rows++;cost.V.emplace_back(Cut(100*x,100*y,100*t,0,A,B),true);
    }
    assert(h.eof()&&rows==129);
}
// The penultimate rotation excludes all heights at least six.
void tall(Stable&S){
    assert(S.run(5,true)==0);
    bool unit=false,bad=false;
    for(int h=1;h<8;h++){
       Z f[8];
       for(int g=0;g<8;g++)f[g]=S.C[g^h].divide(11)*S.q0[g];
       for(int g=0;g<8;g++)for(int j=0;j<g;j++){
           assert((f[g]-f[j]).div(8));
           auto z=(f[g]-f[j]).divide(3);
           unit|=(z.a+z.b+z.c+z.d)&1;
           bad|=!(z*z-z*f[g]).div(2);
       }
    }
    assert(unit&&bad);
}

struct Record{ int id; Basis E; Spec a; };
struct Audit {
    ll ct[8][8]{};
    vector<Record> rows;
    void visit(int id,int lev,const Basis&b,const Vac&V,const Spec&a,F m,Context&T){
        for(auto&r:V.Z.A){
            U z=0;for(int j=0;j<sizev;j++)z+=a[j]*r[j];assert(!(z&(MM-1)));
        }
        assert((m==F{0,0,0,0,0,0,0,8}));
        for(int k=0;k<6;k++){
           assert(a[A(k)]+a[B(k)]==(k<5?D:D/2));
           if(k<5)assert(!a[Ck(k)]);
        }
        assert(2*a[t]-a[v]==D&&a[Nk(6)]==D);
        Stable S(a,0,V);
        if(lev==6){tall(S);return;}
        GTest gt(S,m,0,5);
        for(auto w:T.reduce(m).a)gt.H.add(w);
        auto R=gt.parity(orth(gt.H));assert(RP::closed(R));
        Lattice RR(32);for(auto w:R.a)RR.add(w);
        Project p;
        F u=p.get(a,0),v=p.get(a,1);assert(res(u)==1);
        F y=power(u,191,32);assert(times2(u,y,32)==::one);
        assert(RR.contains(times2(v,y,32)));
        auto E=extend(orbit_order(b),RR,y);
        rows.push_back({id,E,a});
    }
    void project(const vector<Basis>&O){
       Bounds32 cost;addweights(cost);
       int id=-1,keep=0;
       assert(O.size()==6484);
       for(auto&b:O){
           ++id;
           Odd mask(5,0,b);if(!mask.ok(mask.H))continue;
           ++keep;
           Gram G(32,b,basefour::equations(32,0,b));
           Vac V(32,b,G,3,1<<23);
           for(int lev:{6,5}){
              if(lev==5)lens::restrict(V,b,5,true);
              Projection L(0,V,b,cost,lev);
              L.search(b,0);if(L.pass.empty())continue;
              map<F,vector<Spec>> M;
              for(int i=0;i<int(L.pass.size());i++){
                 F top{};copy_n(L.total[i].begin(),8,top.begin());M[top].push_back(L.pass[i]);
              }
              Gather P(lev,b,V,L.L);
              auto& n=ct[lev];
              n[0]++;n[1]+=L.pass.size();
              ll h=0;
              for(auto&[m,row]:M){
                 R6 K(P,V,m,lev);
                 for(auto&u:row)K.enter(u);
                 n[2]+=K.ct[58];n[3]+=K.ct[63];n[4]+=K.ct[68];
                 for(auto&u:K.rows)visit(id,lev,b,V,u,m,P.T);
                 h+=K.rows.size();
              }
              n[5]+=h;n[6]+=h>0;
           }
       }
       assert(keep==2985);
       for(int k:{5,6}){
          cout<<"Height "<<k;for(int i=0;i<7;i++)cout<<" "<<ct[k][i];cout<<endl;
       }
       assert(ct[5][5]==20960&&ct[6][5]==624);
    }
};
}
// Projective classes, the trace test on seven units,
// and the 377 trace words at scale 2^14.
namespace uppermom {
using namespace unittrace120;
Basis doubled(Basis E){
   for(auto& x:E)x=2*x;
   return E;
}
void register_targets(Basis W){
   Slice S(kernel(W,254),0);
   S.each([&](F z){
       if(!C.good(z,0,false))return false;
       auto p=profile(z,0,false);assert(p);
       int m=p->first;
       F u=power(base_m(m,16),95,16);
       auto y=pack4(normal(mul(u,residue(z,16),16),16));
       tor.targets.insert(y);targets.insert({m,y});
       return false;
   });
}
void descend(int j,E7 a,int b){
   assert(j<L);
   auto& T=step[j];
   F u=T.eval(T.base[b],a);
   for(int i=0;i<int(T.shifts.size());i++){
       auto&v=T.scan[i];ll d=0;
       for(int h=0;h<8;h++)d+=ll(u[h])*v[h];
       if(d%T.p)continue;
       ++T.leaves;
       E7 y;for(int k=0;k<7;k++)y[k]=a[k]+T.shifts[i][k];
       descend(j+1,y,b);
   }
}
void trace_test(){
   start();identities();tor.run();
   for(int i=0;i<8;i++)for(int j=0;j<8;j++)gcd_sf[i][j]=gcd(sf[i],sf[j]);
   for(int j=0;j<L;j++)step[j].init(primes[j],j?step[j-1].q:period0);
   int last=-1;
   for(auto [m,key]:targets){
       if(last!=m){
           last=m;
           for(auto& S:step){
               int k=m,p=S.p;
               if(p==3)k&=~1;
               if(p==5)k&=~2;
               S.scan=S.tests[k!=m].data();
               F v=one;
               for(int i=2;i<11;i++)if(k>>(i-2)&1)v=mododd(prod(v,generators[i]),p);
               for(int h=0;h<2;h++){
                   F w=mododd(radical(v),p);
                   for(int i=0;i<8;i++)S.base[h][eta[i]]=w[i];
                   v=mododd(prod(v,prod(generators[7],generators[7])),p);
               }
           }
       }
       for(auto&[a,h]:tor.by.at(key))descend(0,a,h);
   }
   cout<<"Unit trace "<<targets.size();
   for(auto&s:step)if(s.leaves)cout<<" "<<s.p<<"/"<<s.leaves;
   cout<<endl;
   assert(targets.size()==64);
}
// As Slice at induction, with trace 32 mod 64.
Slice induction(Basis W){
    Slice S(kernel(W,255),0);
    if(S.empty)return S;
    auto odd=[](const F&z){int a=tr(residue(z,64));assert(!(a%32));return rem2(a/32,2);};
    int i=0;while(i<int(S.R.size())&&!odd(S.R[i]))++i;
    if(i<int(S.R.size())){
        if(!odd(S.x))S.x=S.x+S.R[i];
        for(int k=0;k<int(S.R.size());k++)if(k!=i&&odd(S.R[k]))S.R[k]=S.R[k]+S.R[i];
        S.R[i]=2*S.R[i];S.v=adapt(S.R);
    }
    if(!odd(S.x))S.empty=true;
    return S;
}
struct Positive:Solver<full_count>{
    bool passes(Basis W){
        for(int i=0;i<full_count;i++)B.B[i][i]=1<<14;
        exact(induction(W),0,0,true);
        if(!hits)return false;
        for(auto s:supports()){
            auto R=kernel(W,s.mask);
            if(s.d==1){small(s,R[0]);continue;}
            cut(R);
            for(int n=1;n<2*(12+s.g);n++){
                Slice T(R,n);
                if(!T.empty)split(T.R,T.v,T.x,n,s.g,0,4*(12+s.g)-2*n);
                cut(R);
            }
        }
        return B.solve(ref,false);
    }
};
void leading_residues(Basis W){
    Slice S=induction(W);
    int n=0;
    S.each([&](F z){
       if(!C.good(z,0,true))return false;
       ++n;
       auto p=profile(z,0,true);assert(p&&p->first==0);
       auto g1=mul(power(residue(z,16),95,16),residue(act(1,z),16),16);
       assert(rem2(tr(g1),4)==2);
       auto [u,v]=C.H.at(pack4(normal(residue(z,16),16))).at(0);
       for(int h=1;h<8;h++){
          assert(mododd(act(h,u)-sign(2,h)*u,3)==F{});
          assert(mododd(act(h,v)-sign(3,h)*v,5)==F{});
       }
       return false;
    });
    assert(n>0);
}
void reduce(vector<gp::Record>& rows){
    normalizer=prod(generators[4],generators[4]);
    powers.init();cosets.init();
    set<Basis> all,kill;
    for(auto&r:rows){
       all.insert(r.E);
       if(r.a[probe::x])kill.insert(r.E);
    }
    for(auto E:kill)register_targets(doubled(E));
    trace_test();
    int M=0;
    for(auto E:all){
       Basis W=doubled(E);
       int off=0;Slice S(kernel(W,254),0);
       S.each([&](F z){if(C.good(z,0,false))off++;return false;});
       if(kill.count(E)||(!off&&!Positive().passes(W))){
           if(kill.count(E))assert(!Positive().passes(W));
           kill.insert(E);++M;
       }else leading_residues(W);
    }
    rows.erase(remove_if(rows.begin(),rows.end(),[&](auto&r){return kill.count(r.E);}),rows.end());
    cout<<"Moment lattices "<<all.size()<<" rejected "<<M<<" lifts "<<rows.size()<<endl;
    assert(all.size()==18&&M==7&&rows.size()==7968);
}
}
// Simultaneous rows at dyadic twist one and joint projections of Q8.
namespace crows{
using namespace gp;
using namespace four120;
using Z4=four120::Z;
int val(Z4 z){ return PS::sval(z); }
Z4 invv(Z4 z,int k){
    z=z.divide(k/4);
    for(int i=0;i<(k&3);i++)z=(z*Z4{1,1,1,1}).divide(1);
    return z.inv();
}
Z4 strip(Z4 z,int k){
    z=z.divide(k/4);for(int i=0;i<(k&3);i++)z=(z*Z4{1,1,1,1}).divide(1);return z;
}
struct Visit{
    const Spec&a;const Basis W;
    static constexpr int m=8192;

    Tri<7> L{m};
    F lim{};


    explicit Visit(const Spec&a,const Basis&W):a(a),W(W){
       auto V=basefour::maps8();
       for(auto d:D0){
           RowU<7> t{};for(int i=0;i<7;i++)t[i]=d[i]*(m/8);L.add(t);
       }
       for(auto b:W)for(auto& H:V){
          RowU<7> t{};
          for(int i=0;i<8;i++)for(int k=0;k<7;k++)t[k]+=b[i]*H[i][k]*(m/256);
          L.add(t);
       }
       for(int i=0;i<6;i++){
          int p=a[A(i)]/(D/32),q=a[probe::X(i)]/(D/32);assert(a[A(i)]==p*(D/32));
          lim[i]=8*(32*p-q*q);
       }
       int t=a[probe::t]/(D/32),r=a[probe::r]/(D/32);
       lim[6]=128*(t+r)-8*r*r;
       L.reduce();
    }
    Mat eval(F x)const{
       Mat y{};
       for(int h=0;h<8;h++){
           Z4 z{};
           for(int i=0;i<4;i++){
              int u=0;for(int j=0;j<7;j++)u+=D0[i+(h&4)][j]*x[j];
              assert(!(u%8));
              z=z+four120::root[i]*U(u/8);
           }
           y[h]=z.shift(h);
       }
       return y;
    }
};
}
namespace crows{
using ::operator+;using ::operator-;
constexpr int zsize=27;
using Vect=RowU<zsize>;
constexpr int mZ=4096;
struct ZSys{
   // K7 qK2[2] at 0,1 qK3[4] at 2,3,4,5 q U_7 at 6
   // u[5] at 7..11 z[7] at 12..18 x[7] at 19..25
   Tri<zsize> L{mZ};
   ZSys(Basis A,bool neg){
      Vect K[5][8][8]{};
      for(int i=0;i<7;i++){
         K[0][0][i][19+i]=1;
         K[1][0][i][12+i]=1;
         if(i<2){K[2][1][i][7+i]=1;}
         else if(i<5){
            K[3][1][i][7+i]=1;K[3][3][i][7+i]=i<4?-1:1;
         }else if(i==5){
            for(int l=0;l<2;l++)K[2][l][i][l]=1;
            for(int l=0;l<4;l++)K[3][l][i][l+2]=1;
            K[4][2][i][6]=K[4][6][i][6]=neg?32:64;
         }
      }
      auto M=lens::highmaps();
      for(int d=0;d<=4;d++){
         int n=1<<max(d-1,0);
         for(int l=0;l<n;l++){
            for(auto a:D0){
               Vect u{};
               for(int k=0;k<8;k++)for(int j=0;j<zsize;j++)u[j]+=a[k]*K[d][l][k][j]*(mZ/(d?16:8));
               L.add(u);
            }
         }
      }
      for(auto a:A)for(int g=0;g<(neg?1:8);g++){
         F d=residue(act(g,a),mZ),X[5][2]{};
         for(int i=0;i<=4;i++){
            for(int f=0;f<2;f++){
               F v{};for(int j=0;j<8;j++)v=v+d[j]*M[f][j];
               X[i][f]=residue(v,mZ);
            }
            d=residue(act(5,times2(d,d,mZ)),mZ);
         }
         for(int k=0;k<=4;k++)for(int l=0;l<(1<<max(k-1,0));l++)for(int f=0;f<2;f++){
            Vect r{};
            for(int j=0;j<=k;j++){
               int q=1<<max(j-1,0),s=(j<k&&(j==0||!(l&q)))?-1:1;
               for(int i=0;i<7;i++)for(int p=0;p<zsize;p++)r[p]+=X[k-j][f][i]*K[j][l%q][i][p]*q*s*(16>>k);
            }
            L.add(r);
         }
      }
      L.reduce();
   }
};
struct G3{
   using LL=long long;
   using T=array<LL,3>;
   T a[3]{};
   void take(T v,int s){for(int i=0;i<3;i++)for(int j=0;j<3;j++)a[i][j]-=s*v[i]*v[j];}
   bool ok(int k=3)const{
      for(int i=0;i<k;i++)if(a[i][i]<0)return false;
      for(int i=0;i<k;i++)for(int j=0;j<i;j++)if(a[i][i]*a[j][j]<a[i][j]*a[i][j])return false;
      if(k==3)for(int i=0;i<1;i++){
         LL d=0;for(int j=0;j<3;j++){int u=(j+1)%3,v=(j+2)%3;d+=a[0][j]*(a[1][u]*a[2][v]-a[2][u]*a[1][v]);}
         if(d<0)return false;
      }
      return true;
   }
   G3()=default;
   G3(const Spec&u,int i){
      constexpr int q=64;
      LL X=u[probe::X(i)]/(D/q),Y=u[probe::Y(i)]/(D/q),p=i==6?u[probe::t]/(D/q):u[A(i)]/(D/q),b=i==6?q:u[B(i)]/(D/q);
      if(i==6){
         a[0][0]=8*q*(p+X)/2;a[1][1]=8*q*q;
         a[1][0]=a[0][1]=8*q*X;
         take({X,Y,0},8);assert(ok(2));
      }else{
         a[0][0]=8*q*p;a[1][1]=8*q*b;a[2][2]=8*q*q;
         a[0][2]=a[2][0]=8*q*X;
         a[1][2]=a[2][1]=-8*q*Y;
         take({X,Y,p-b},8);assert(ok(i==5?2:3));
      }
   }
};
}
namespace crows{
struct XU{
    const Visit&J;
    G3 G[2];
    const Spec&a;
    Tri<zsize> T{mZ};
    using Sol=tuple<int,int,int,F,int,int>; // s,u2,n,x 
    vector<Sol> out;
    bool neg;
    XU(const Visit&J,const ZSys&Z,bool neg):J(J),G{G3(J.a,2),G3(J.a,4)},a(J.a),neg(neg){
       T=Z.L;
       auto put=[&](int k){Vect u{};u[k]=1;T.add(u);};
       auto rel=[&](int i,int j,int k){Vect t{};t[i]=1;if(j>=0)t[j]=1;t[6]=-k;T.add(t);};
       put(2);put(4);
       if(!a[B(5)])rel(3,5,neg?32:64);
       if(!a[B(5)])put(17);
       if(2*abs(a[probe::X(5)])==D)rel(24,-1,(neg?16:32)*a[probe::X(5)]/D);
       for(int i=0;i<5;i++){
          int b=a[B(i)],p=a[A(i)],x=a[probe::X(i)],y=a[probe::Y(i)];
          if(!b||!p)put(7+i);
          if(!b)put(12+i);
          else if(abs(y)==b){Vect z{};z[7+i]=y>0?1:-1;z[12+i]=2;T.add(z);}
          if(!p)put(19+i);
          else if(abs(x)==p){Vect z{};z[7+i]=x>0?-1:1;z[19+i]=4;T.add(z);}
       }
       if(a[probe::v]==D)put(18);
       if(!neg)for(auto&k:J.L.A){
          Vect z{};for(int i=0;i<7;i++){assert(!(k[i]&1));z[19+i]=k[i]/2;}T.add(z);
       }
       // move u2 to position 18
       auto X=T;T=Tri<zsize>(mZ);
       for(auto u:X.A){
          swap(u[9],u[18]);swap(u[6],u[17]);swap(u[11],u[16]);T.add(u);
       }
       T.reduce();
    }
    Tri<zsize> Y{mZ};
    F x{};
    int s=0,M=0;
    void visit(int k){
        if(k<0){
           auto &v=Y.A[18];U z=0;for(int i=0;i<7;i++)z-=x[i]*v[19+i];
           int d=v[18];if(z&(d-1))return;
           int p=(z&(mZ-1))/d,m=mZ/d;
           int b=isqrt(32768/s);
           U0=J.eval(x);
           for(int u=p;u<=b;u+=m){
              assert(!(u&1));G3 g=G[0];g.take({x[2]*2,u/2,u},s);if(!g.ok(3))continue;
              auto h=val(U0[0]);if(h>=28||h!=val(U0[4]))continue;
              auto&v7=Y.A[17];U w7=0;for(int i=0;i<7;i++)w7-=x[i]*v7[19+i];w7-=u*v7[18];
              int b7=isqrt(8/s);
              for(int u7=-b7;u7<=b7;u7++)if(((w7-u7*v7[17])&(mZ-1))==0){
                 auto&v3=Y.A[16];U w=0;for(int i=0;i<7;i++)w-=x[i]*v3[19+i];w-=u*v3[18];w-=u7*v3[17];
                 int g3=v3[16];if(w&(g3-1))continue;
                 int r3=(w&(mZ-1))/g3,t3=mZ/g3;
                 int lo=u?-b:1;for(int u3=lo+rem2(r3-lo,t3);u3<=b;u3+=t3){
                    assert(!(u3&1));G3 gg=G[1];
                    if(abs(a[probe::Y(4)])==D/2)gg.take({2*x[4],u3/2*(a[probe::Y(4)]>0?-1:1),u3},s);
                    else gg.take({2*x[4],0,u3},s);
                    if(!gg.ok(3))continue;
                    x[7]=u7;out.push_back({s,u,h,x,M,u3});
                 }
              }
           }
           return;
        }
        auto&v=Y.A[19+k];U z=0;for(int i=k+1;i<7;i++)z-=v[19+i]*x[i];
        int d=v[19+k];if(z&(d-1))return;
        int p=(z&(mZ-1))/d,m=mZ/d;
        int b=isqrt(J.lim[k]/s);
        for(int y=-b+rem2(b+p,m);y<=b;y+=m){
           x[k]=y;visit(k-1);
        }
    }
    bool possible(F x,int u,int v){
        for(int i=0;i<7;i++)if(x[i]%2)return false;
        for(int g=0;g<8;g++){
            Vect w{};for(int i=0;i<7;i++)w[19+i]=U(x[i]/2*sign(g,label[i]));
            w[18]=U(u*32*sign(2,g));w[16]=U(v*32*sign(3,g));w[17]=U(x[7]*sign(7,g));
            U h=0;for(int i=16;i<=25;i++){
                U z=0;for(int j=i;j<=25;j++)z+=w[j]*Y.A[i][j];
                h|=z;
            }
            if(!(h&(mZ-1)))return true;
        }
        return false;
    }
    Mat U0{};
    void run(Support h){
       if(!(h.mask>>2&1)&&!(h.mask>>3&1))return;
       s=8>>h.g;M=h.mask;Y=T;if(!(M>>2&1)){Vect u{};u[18]=1;Y.add(u);}
       for(int i=0;i<7;i++)if(!(M>>label[i]&1)){
          Vect u{};u[19+i]=1;Y.add(u);
          if(i<5&&i!=2){Vect u{};u[7+i]=1;Y.add(u);}
          if(i==6){Vect u{};u[9]=1;Y.add(u);}
          else if(i==5){Vect u{};u[6]=1;Y.add(u);}
          else{Vect u{};u[12+i]=1;Y.add(u);}
       }
       if(!(M>>7&1))for(int i=0;i<7;i++){Vect u{};u[i==6?17:i]=1;Y.add(u);}
       Y.reduce();
       if(!neg)visit(6);
    }
};
}
namespace crows{
using Token=array<uint8_t,140>;
struct Trace{
  Mat lambda[8]{};
  Trace(Mat X,int n){
     for(int i=0;i<8;i++){
        auto z=invv(X[i],n);
        for(int g=0;g<8;g++)lambda[g][i]=strip(X[g^i],n)*z;
     }
  }
  Token sum(int d,int e,int s,int u,int v){
      Token out{};int t=0,i=d==2?1:5,j=e==2?1:5;
      for(int h=1;h<8;h++)for(int k=0;k<=h;k++){
         Mat y{};Z4 z{};
         for(int l=0;l<8;l++){
            y[l]=lambda[h][l]*lambda[k][l];
            z=z+y[l]*U(sign(l,d^e));
         }
         if(!s)z=(y[0]*8+(y[i]+y[j])*U(d==e?4:-4)-z)*8;
         else z=z*U(u*v*s);
         auto put=[&](U a){assert(!(a&7));out[t++]=a*(h==k?1:2);};
         put(z.a);put(z.b);put(z.c);put(z.d);
      }
      return out;
  }
};
Token operator-(Token a,const Token& b){for(int i=0;i<a.size();i++)a[i]-=b[i];return a;}
struct RowQ{
 int s,n,m,u,v;
 F x;
 Token sig[3];
};
struct Table{
 Visit&J;
 vector<RowQ> R;
 Token need[3];
 Table(Visit&J,Stable&S):J(J){
     Mat a=S.C;for(auto&x:a)x=x.divide(11);
     Trace f(a,0);
     bool divides=false;
     for(int i=0;i<8;i++)for(int g=1;g<8;g++){
          Z4 d=f.lambda[g][i]-f.lambda[g][0];
          if(d.div(8)){d=d.divide(3);divides|=(d.a+d.b+d.c+d.d)&1;}
     }
     assert(divides);
     need[0]=f.sum(2,2,0,0,0);need[1]=f.sum(3,3,0,0,0);need[2]=f.sum(2,3,0,0,0);
 }
 bool canon(int u,int v,F x){
    for(int h=0;h<8;h++){
       int t=sign(u?2:3,h);
       if(v&&t*v*sign(3,h)<v)return false;
       if(v&&t*v*sign(3,h)>v)continue;
       for(int i=0;i<8;i++){
          int z=x[i]*t*sign(i==7?7:label[i],h);
          if(z<x[i])return false;
          if(z>x[i])break;
       }
    }
    return true;
 }
 void add(int s,int u,int n,F X,int m,int v){
     assert(!(u%64||v%64));u/=64;v/=64;
     if(!canon(u,v,X))return;
     RowQ p{s,n,m,u,v,X,{}};
     Trace f(J.eval(X),n);
     p.sig[0]=f.sum(2,2,s,u,u);p.sig[1]=f.sum(3,3,s,v,v);p.sig[2]=f.sum(2,3,s,u,v);
     R.push_back(p);
 }
};
struct Match{
 Table&B;
 using List=array<int,8>;
 vector<int> cost,ord;
 vector<List> live;
 List ids{};
 map<Token,vector<int>> final[9];
 F rem{};
 int which,rp;
 bool keep(int i)const{
   auto&r=B.R[i];
   for(int j=0;j<8;j++)if(rem[j]<r.s*r.x[j]*r.x[j])return false;
   return true;
 }
 void rec(int k,int st,int left,int x,Token w){
   auto a=final[left].find(w);
   if(a!=final[left].end())for(int b:a->second)if(b>=st){
      int i=ord[b];auto&r=B.R[i];if(x!=r.s*r.x[rp]*(which?r.v:r.u)||!keep(i))continue;
      ids[k]=i;List u{};for(int j=0;j<=k;j++)u[j]=1+ids[j];live.push_back(u);
   }
   for(int b=st;b<(int)ord.size()&&2*cost[ord[b]]<=left;b++){
      int i=ord[b];if(!keep(i))continue;
      auto&r=B.R[i];ids[k]=i;
      for(int j=0;j<8;j++)rem[j]-=r.s*r.x[j]*r.x[j];
      rec(k+1,b,left-cost[i],x-r.s*r.x[rp]*(which?r.v:r.u),w-r.sig[which]);
      for(int j=0;j<8;j++)rem[j]+=r.s*r.x[j]*r.x[j];
   }
 }
 Match(Table&B,int k):B(B),which(k),rp(k?4:2){
   for(int i=0;i<(int)B.R.size();i++){
      auto&r=B.R[i];int t=which?r.v:r.u;
      cost.push_back(r.s*t*t);
      if(t)ord.push_back(i);
   }
   stable_sort(ord.begin(),ord.end(),[&](int i,int j){return cost[i]<cost[j];});
   for(int b=0;b<(int)ord.size();b++){int i=ord[b];final[cost[i]][B.R[i].sig[which]].push_back(b);}
   rem=B.J.lim;rem[7]=8;
   int x=B.J.a[probe::X(rp)]/(D/32);
   rec(0,0,8,8*x,B.need[k]);
 }
};
struct Joint{
 using List=Match::List;
 using Key=vector<int>;
 Table&B;
 vector<Key> rows;
 map<Key,vector<Key>> left,right;
 void collect(Match&S, map<Key,vector<Key>>&v){
    for(auto y:S.live){
       auto w=B.need[2];Key shared,solo;
       for(auto i:y)if(i){
          auto&r=B.R[i-1];
          if(r.u*r.v){shared.push_back(i-1);w=w-r.sig[2];}
          else solo.push_back(i-1);
       }
       if(w!=Token{})continue;
       sort(shared.begin(),shared.end());v[shared].push_back(solo);
    }
 }
 Joint(Table&B,Match&L,Match&R):B(B){
   collect(L,left);collect(R,right);
   for(auto&[k,ls]:left)if(right.count(k))for(auto&a:ls){
      auto x=k;x.insert(x.end(),a.begin(),a.end());
      for(auto&b:right[k]){
         F tmp=B.J.lim;tmp[7]=8;auto y=x;y.insert(y.end(),b.begin(),b.end());bool ok=true;
         for(int i:y){
            auto&r=B.R[i];
            for(int j=0;j<8;j++)if((tmp[j]-=r.s*r.x[j]*r.x[j])<0)ok=false;
         }
         if(ok){rows.push_back(x);break;}
      }
   }
 }
};
}

namespace crows {
struct Info{
 set<int> full(int n,F z,bool coarse,int k){
    set<int> res;
    for(int m:six120::C.coarse[pack3(z)]){
        const auto&t=six120::C.masks[m];int s=t.sig^((n&1)?six120::C.sigpi:0);
        s=min(s,255^s);
        if(!s)continue;
        if(!coarse){
           F w=normal(mul(residue(z,16),t.inv,16),16);
           auto it=six120::C.H.find(pack4(w));
           if(it==six120::C.H.end())continue;
           bool ok=false;
           for(auto[a,b]:it->second){
              F u=mododd(prod(prod(a,t.a),powodd(prod(generators[4],generators[4]),24-3*k,3)),3);
              if((m&1)||tr(prod(u,powodd(rho,3*n,3)))%3==0)ok=true;
           }
           if(!ok)continue;
        }
        res.insert(s);
    }
    return res;
 }
 set<int> list(Basis W,int M,int n){
    if(bits(M)==1){int k=ord2(M);int s=0;for(int g=0;g<8;g++)if(sign(k,g)<0)s|=1<<g;return {min(s,255^s)};}
    auto R=kernel(uppermom::doubled(W),M);for(int i=0;i<n;i++)cut(R);
    int b=0;set<int> out;
    auto v=adapt(R);if(v[0])return out;
    int t=0;for(int i:v)t+=max(0,(19-i)/4);
    bool coarse=t>19;
    auto loop=[&](auto&&loop,int i,F z)->void{
       if(i<int(R.size())){
          int k=max(0,((coarse?15:19)-v[i])/4);
          for(int r=0;r<(1<<k);r++){
             loop(loop,i+1,z);z=residue(z+R[i],16);
          }
       }else if(res(z)){
           int k=0;while(res(z)!=1){++k;assert(k<3);z=mul(z,uppermom::normalizer,16);}
           for(int s:full(n,z,coarse,k))out.insert(s);
       }
    };
    loop(loop,0,{});return out;
 }
};
}
namespace crows {
using Plan=vector<array<int,7>>;
using Data=set<pair<int,Plan>>;
struct Check {
    Data chosen;
    map<tuple<Basis,int,int>,int> signs;
    set<pair<Basis,int>> first;
    int signatures(Basis E,int m,int n){
        auto [it,fresh]=signs.emplace(make_tuple(E,m,n),0);
        if(!fresh)return it->second;
        for(int x:Info().list(E,m,n)){
            const F code={0,85,51,102,15,90,60,105};
            int i=find(code.begin(),code.end(),x)-code.begin();
            if(i==8){assert(m==84&&(x==3||x==12||x==48||x==63));i=0;}
            else assert(i>0&&(m>>i&1));
            it->second|=1<<i;
        }
        return it->second;
    }
    void primitive(const Visit&J,int d){
        if(!first.emplace(J.W,d).second)return;
        for(int v=0;v<=90;v++)for(int w=0;w<=90;w++)for(int z=0;z<=(d==11?45:0);z++){
            if(!v&&w==z)continue;
            int size=1<<max(0,(v>0)+(w>0)+(z>0)-1);
            if(size*max({v*v,w*w,4*z*z})>8192)continue;
            bool ok=true;
            for(auto& l:J.L.A)if((l[2]*v+l[4]*w+l[5]*z)&8191){ok=false;break;}
            if(ok)assert(!((v|w|z)&31));
        }
    }
    void one(const gp::Record&r,const Basis&b,Vac&V){
        const Spec& a=r.a;
        int d=a[probe::v]==D?11:9;
        const gp::Sig p=d==9?gp::Sig{16,0,12,4,8,8,16,0,8,8,8,0,0,-8,-5,14,15}:
                             gp::Sig{16,0,16,0,8,8,16,0,8,8,4,4,0,-8,-7,16,16};
        auto u=gp::sig(a);for(int i=0;i<17;i++)assert(u[i]==p[i]*(D/16));
        assert(!a[probe::Y(5)]&&(a[probe::Y(4)]==0||2*abs(a[probe::Y(4)])==D));
        Stable S(a,0,V);
        Visit J(a,r.E);
        primitive(J,d);
        ZSys H(b,false),N(b,true);
        XU X(J,H,false),Y(J,N,true);
        Table T(J,S);
        for(auto h:supports())X.run(h);
        for(auto&[s,u,n,x,m,v]:X.out)T.add(s,u,n,x,m,v);
        Match P(T,0),Q(T,1);
        Joint U(T,P,Q);
        set<int> checked;
        for(auto& v:U.rows){
            Plan plan;
            bool use=true;
            for(int l:v){
                auto&r=T.R[l];assert(r.u);
                if(r.s==8&&r.n){use=false;break;}
                int G=signatures(J.W,r.m,r.n);
                if(!G){use=false;break;}
                if(r.s==8)assert(G==(1<<5));
                if(checked.insert(l).second){
                   Y.run({r.m,bits(r.m),3-ord2(r.s)});
                   if(Y.possible(r.x,r.u,r.v))
                       assert(d==9&&r.s==2&&r.u==2&&
                             ((r.m==20&&r.n==8)||((r.m==20||r.m==36)&&r.n==12)));
                }
                plan.push_back({r.s,r.u,r.n,r.m,abs(r.v),r.x[2],G});
            }
            sort(plan.begin(),plan.end());
            if(use)chosen.emplace(d,plan);
        }
    }
    void run(const vector<gp::Record>&rows,const vector<Basis>&orders){
        Vac V(32,{},Gram(32,{},basefour::equations(32,0,{})),3);
        for(auto&r:rows)one(r,orders[r.id],V);
        cout<<"Supports "<<chosen.size()<<", signatures "<<signs.size()<<endl;
        ifstream f("octmultiupperangle.txt");assert(f);
        int k,n;ll x;assert(f>>k);for(;k>0;k--)for(int i=0;i<31;i++)assert(f>>x);
        Data cert;
        assert(f>>k);
        for(;k>0;k--){
           int d;assert(f>>d>>n&&n>0&&n<=8);
           Plan v(n);for(auto&l:v)for(auto&y:l)assert(f>>y);
           cert.emplace(d,v);
        }
        assert(cert==chosen&&cert.size()==565);
        cout<<"No high dyadic levels at q=32, j=0"<<endl;
    }
};
}
#ifndef OCTMULTIUPPER_INCLUDE
int main(){
   prepare();next120::cuts("octmultinext.txt");six120::C.init();top120::setup();
   auto O=basefour::orders(5,0);
   gp::Audit A;A.project(O);
   uppermom::reduce(A.rows);
   crows::Check().run(A.rows,O);
}
#endif
