// Paired modes at q = 16, j = 0. C++17 with assertions enabled.
// Verify octmultifivepair.txt with octmultifivepairbound.py first.
#define OCTMULTIFIVEPLUS_INCLUDE
#include "octmultifiveplus.cc"

namespace pair120 {
using namespace four120;
using four120::Profile;
using four120::Class;

// Rows for the stable tests with f(A_g)=g(d).
struct GTest {
   Stable& S;
   struct Test { int t; array<F,8> a,b;
      static F dot2(const array<F,8>& a,F x){
         F z{};
         for(int i=0;i<8;i++)z=z+x[i]*a[i];
         return residue(z,1024);
      }
   };
   vector<Test> tests;
   using QF=array<F,8>;
   GTest(Stable&S):S(S){
      auto row=[&](const Mat& r){
         QF a{};
         for(int i=0;i<8;i++){
            F v=Space::cv(r[i].divide(12));
            for(int h=0;h<8;h++)a[h]=a[h]+prod(v,act(i,::basis[h]));
         }
         for(auto& x:a)x=residue(x,1024);
         return a;
      };
      for(int t=0;t<=4;t++){
         if(t==4&&!S.top)continue;
         for(auto& r:S.P[t].get(S.P[t].st))tests.push_back({t,row(r),{}});
         if(!t)continue;
         int st=S.P[t].st&S.P[t-1].st;
         auto& a=S.P[t].get(st);auto& b=S.P[t-1].get(st);
         for(int h=0;h<int(a.size());h++)tests.push_back({4+t,row(a[h]),row(b[h])});
      }
   }
};

// Lattices of possible dimensions before and after the stable tests.
Lattice orth(const Lattice& L){
  int m=L.q;Lattice T(m);
  for(int k=0;k<8;k++){
      F z{};
      for(int l=k;l>=0;l--){
          int a=l==k?m:0;
          for(int i=l+1;i<=k;i++)a-=z[i]*L.a[l][i];
          assert(!(a%L.a[l][l]));z[l]=a/L.a[l][l];
      }
      T.add(z);
  }
  assert(T.length()+L.length()==8*ord2(m));return T;
}
Lattice apr(Basis B) {
   auto W=six120::orbit_order(B);for(auto&u:W)u=4*u;
   auto L=six120::kernel(W,255); F v{};
   for(auto& b:L)if(six120::res(b)==1){v=b;break;}
   assert(six120::res(v));auto inv=power(residue(v,16),95,16);
   Lattice R(16);for(auto x:L)R.add(times2(x,inv,16));
   return R;
}
Lattice lin(GTest& T,Lattice R){
   auto W=orth(R);
   for(auto& U:T.tests)for(const auto* a:{&U.a,&U.b}){
      if(a==&U.b&&U.t<=4)continue;
      for(int g=0;g<8;g++){
         array<F,8> G{};
         for(int i=0;i<8;i++){
             F v=GTest::Test::dot2(*a,autom[g][i]);
             for(int k=0;k<8;k++){
                assert(v[k]%32==0);
                G[k][i]=v[k]/32;
             }
         }
         for(auto z:G)W.add(z);
      }
   }
   return orth(W);
}
bool closed(const Lattice& R){
   for(auto x:R.a)for(auto y:R.a)
       if(!R.contains(times2(x,y,R.q)))return false;
   return true;
}
Lattice parity(GTest& T,Lattice A){
   vector<array<int,8>> tests;
   for(auto& t:T.tests)if(t.t>4)for(int g=0;g<8;g++){
       F rows[8]{};
       for(int i=0;i<8;i++){
          F z=act(g,A.a[i]);
          F v=GTest::Test::dot2(t.a,z);
          for(auto& x:v){assert(x%512==0);x/=512;}
          F y=GTest::Test::dot2(t.b,times2(z,z,1024));
          F t=residue(y-512*prod(v,v),1024);
          for(int k=0;k<8;k++){
             assert(!(t[k]%512));
             rows[k][i]=t[k]/512;
          }
       }
       for(auto x:rows)tests.push_back(x);
   }
   Lattice H(2);for(auto r:tests)H.add(r);
   auto inv=orth(H);
   Lattice U(16);
   for(auto r:inv.a){
      F x{};for(int i=0;i<8;i++)x=x+r[i]*A.a[i];U.add(x);
   }
   for(auto r:A.a)U.add(2*r);
   return U;
}

// Split the unramified coefficients 1, phi of the Weyl column.
pair<F,F> pairval(Z c,Z v){
   F u=Space::cv(c),y=act(4,Space::cv(v));
   F b=times2(u-y,13*(2*phi-one),16);
   F a=residue(u-times2(phi,b,16),16);
   assert(residue(a+prod(phi,b)-u,16)==F{});
   assert(residue(a+prod(one-phi,b)-y,16)==F{});
   return {a,b};
}
struct Restrict {
    GTest T;
    Lattice R{16},A{16};
    int fail=0;F a{},b{};
    static Basis dual(const Lattice& A){
        Lattice H(16);
        for(auto x:A.a){
            F y{};for(int i=0;i<8;i++)y[i]=rem2(pairing(x,::basis[i]),16);
            H.add(y);
        }
        return orth(H).a;
    }
    Restrict(Stable& S,Basis B):T(S){
       for(auto& w:T.tests)for(int i=0;i<8;i++){
          assert(residue(16*w.a[i],512)==F{});
          assert(residue(16*w.b[i],512)==F{});
       }
       auto G=lin(T,apr(B));
       assert(closed(G));R=parity(T,G);assert(closed(R));
       auto [v,u]=pairval(S.C[0].divide(12),S.C[4].divide(12));
       if(!six120::res(v))swap(v,u);
       a=v;b=u;
       if(six120::res(a)!=1){fail=1;return;}
       for(auto& w:R.a)A.add(times2(a,w,16));
       if(!A.contains(b)){fail=2;return;}
       for(int g=1;g<8;g++)if(!A.contains(act(g,a))){fail=3;return;}
       if(!grams(B,dual(A),S.a))fail=8;
    }
    bool grams(const Basis& B,const Basis& E,const Spec& s){
       int X[12][8][4]{};
       for(int l=0;l<12;l++){
          Mask A;A.init(l);
          for(int h=0;h<8;h++)for(auto& t:A.g[h])if(!t.a){
              int v=s[off+t.i];assert(!(v%4096));
              X[l][h][t.b]+=t.m*(v/4096);
          }
       }
       // Inputs 0 through 3, paired opposite C(E)
       for(int e=0;e<2;e++)for(auto a:e?B:E){
          F x=radical(a),y=radical(act(5,times2(a,a,1024))),z=radical(times2(times2(a,a,1024),times2(a,a,1024),1024));
          for(int l=0;l<12;l++)for(int t=0;t<(e?(l==0?4:2):1);t++){
              F row{};
              for(int h=0;h<8;h++){
                  auto p=X[l][h];
                  ll u=0;
                  if(!t)u=4*x[h]*p[0];
                  if(t==1)u=2LL*(x[h]*p[1]-ll(y[h])*p[0]);
                  if(t==2)u=2LL*x[h]*p[2]-ll(y[h])*p[1]-ll(z[h])*p[0];
                  if(t==3)u=2LL*x[h]*p[3]+ll(y[h])*p[1]-ll(z[h])*p[0];
                  row[h]=rem2(u*rad[h],1024);
              }
              for(auto b:E){
                   auto r=radical(b);
                   if(inner_product(r.begin(),r.end(),row.begin(),0)%1024)return false;
              }
          }
       }
       return true;
    }
};

// Candidate sign characters of unit classes on the trace-zero hyperplane.
struct Signatures {
    map<Basis,int> cache;
    int bits(const Lattice& A){
        auto it=cache.find(A.a);if(it!=cache.end())return it->second;
        Basis W=Restrict::dual(A);for(auto& x:W)x=4*x;
        // Include 64 O and take the triangular basis expected by kernel.
        Lattice L(64);for(auto x:W)L.add(x);
        int answer=0;
        six120::Slice S(six120::kernel(L.a,254),0);
        S.each([&](F z){
            using namespace six120;
            for(int m:C.coarse[pack3(z)]){
                const auto& t=C.masks[m];int sig=t.sig;
                if(sig==0||sig==255)continue;
                F w=normal(mul(residue(z,16),t.inv,16),16);
                auto it=C.H.find(pack4(w));if(it==C.H.end())continue;
                for(auto& [a,b]:it->second){
                    if(!(m&1)&&tr(mododd(prod(a,t.a),3))%3)continue;
                    int label=0;
                    for(int h=1;h<8;h++){
                        bool good=true;
                        for(int g=0;g<8;g++)if((((sig>>g)^sig)&1)!=(sign(h,g)<0))good=false;
                        if(good)label=h;
                    }
                    answer|=1<<label; // bit zero means an unclassified signature
                }
            }
            return false;
        });
        cache.emplace(A.a,answer);return answer;
    }
};
struct Angles {
    map<Profile,vector<int>> rows;
    Angles(){
        ifstream f("octmultifivepair.txt");assert(f);
        string s;while(getline(f,s)){
            istringstream y(s);int tag;Profile p{};
            assert(y>>tag);for(int& a:p)assert(y>>a);
            rows[p].push_back(tag);
        }
    }
    int covers(const Spec& a,int mask){
        int yes=0;
        for(int tag:rows[profile(a)])if(!(mask&~tag))yes|=1<<(tag>>8);
        return yes;
    }
};

// Search with the two active coordinates first.

struct Active{
    using Row=RowU<21>;
    int m=PS::M;
    PS& P;
    int i,j,b;
    Tri<21> H{PS::M};
    PS::Col order{};
    int calls=0,stop=500000,limit=50000;
    int sats[7]{};
    Active(PS& P,int i,int j,int b):P(P),i(i),j(j),b(b){
       int l=20; order[l--]=i;order[l--]=j;
       for(int k=20;k>=0;k--)if(k!=i&&k!=j)order[l--]=k;
       for(auto& r:P.G.A){
          Row x{};for(int k=0;k<21;k++)x[k]=r[order[k]];H.add(x);
       }
       for(int sign:{-1,1}){
          Row x{};x[20]=m/b;x[19]=(m/b)*sign;H.add(x);
       }
       H.reduce();
    }
    void rec(int h,int mask){
       if(++calls>stop||int(P.out.size())>=limit)return;
       if(h==18&&!mask)return;
       if(h==11&&!P.check(0))return;
       if(h==4&&!P.check(1))return;
       if(h==-1){
          if(P.check(2)&&P.good(mask,2))P.out.push_back(P.X);
          return;
       }
       int k=order[h];auto& r=H.A[h];U u=0;
       for(int l=h+1;l<21;l++)u-=r[l]*P.X[order[l]];
       if(u&(r[h]-1))return;
       int step=m/r[h],z=(u&(m-1))/r[h];
       if(!z){P.X[k]=0;rec(h-1,mask);}
       int bm=mask|(1<<(k%7)),s=PS::size(bm);
       if(PS::size(mask)<s){
          for(int l=h+1;l<21;l++)if(s*P.X[order[l]]*P.X[order[l]]>P.max2[order[l]])return;
       }
       int hi=isqrt(P.max2[k]/s),lo=!mask||PS::size(mask)<s?1:-hi;
       for(int x=lo+rem2(z-lo,step);x<=hi&&calls<stop;x+=step)if(x){
           P.X[k]=x;rec(h-1,bm);
       }
    }
    static int val(PS& P,int i,int j){
       int v=48;
       for(int h=1;h<8;h++)if(sign(label[i]^label[j],h)==1){
          for(auto& f:P.S.L)v=min(v,PS::sval(f[0]-f[h]));
       }
       return v;
    }
};
// The supports where V=C T^8 C^{-1} couples to induction.
struct Probe {
    using Vec=PS::Col;
    using OrbitCost=array<int,6>;
    using Bounds=array<int,28>;
    static constexpr int q=16,m=4096,ns=8+3*36;
    PS& P;
    int i,j,h1;
    int angles;
    struct Orbit {
        Vec r{};
        int s=0,v=0;
        OrbitCost cost{};
        Bounds cap{};
        array<Z,3*ns> sig{};
        bool determined=false;
        vector<int> reps;
    };
    Orbit base;
    vector<Orbit> pool;
    OrbitCost goal{};
    Bounds rem{};
    int eta(int k,int g)const{return sign(label[k],g);}
    static Z shrink(Z z,int v){
        z=z.divide(v/4);
        for(int l=0;l<v%4;l++)z=(z*Z{1,1,1,1}).divide(1);
        return z;
    }
    void init(Orbit& x){
        int mask=0;
        for(int k=0;k<21;k++)if(x.r[k])mask|=1<<(k%7);
        for(int g=0;g<8;g++){
            bool ok=true;
            for(int h:x.reps){
                int seen=0;
                for(int k=0;k<7;k++)if(mask>>k&1)seen|=eta(k,g^h)>0?1:2;
                if(seen!=3)ok=false;
            }
            if(ok)x.reps.push_back(g);
        }
        int s=x.s=x.reps.size();assert(s==PS::size(mask));
        for(int k=0;k<2;k++){
            int d=k?j:i;
            x.cost[3*k]=s*x.r[d]*x.r[d];
            x.cost[3*k+1]=s*x.r[d]*x.r[14+d];
            x.cost[3*k+2]=s*x.r[d]*x.r[7+d];
        }
        for(int k=0;k<7;k++){
            int c=x.r[14+k],b=x.r[7+k];
            x.cap[k]=s*c*c; x.cap[7+k]=s*b*b;
            x.cap[14+k]=s*(2*c+b)*(2*c+b);
            x.cap[21+k]=s*(2*c-b)*(2*c-b);
        }
        P.X=x.r;x.v=PS::sval(P.eval(0)[0]);
    }
    void fill(Orbit& x,bool induction=false){
        if(x.determined)return;x.determined=true;
        array<Mat,4> a{};
        if(induction){
            for(int g=0;g<8;g++)x.reps.push_back(g);
            for(int d=0;d<=3;d++)for(int g=0;g<8;g++)a[d][g]=P.S.S.P[d].p[g].divide(12);
        }else{
            P.X=x.r;assert(P.check(0)&&P.check(1)&&P.check(2));
            a={P.ct,P.bt,P.jt,P.lt};
        }
        for(int h:x.reps){
            int v=PS::sval(a[0][h]);assert(v==x.v&&v<24);
            Z inv=shrink(a[0][h],v).inv();
            int n[2]{};
            for(int l=0;l<2;l++){
                int g=h^(l?h1:0);
                int u=x.r[i]*eta(i,g)+x.r[j]*eta(j,g);
                assert(!(u%4));n[l]=induction?64*(g==0)-8*(eta(i,g)+eta(j,g)):u/4;
            }
            int pos=0;
            auto add=[&](Z f){
                for(int k=0;k<=2;k++){x.sig[pos]=x.sig[pos]+f*U(n[k/2]*n[(k+1)/2]);pos++;}
            };
            for(int d=0;d<=3;d++){
                Mat f{};
                for(int k=0;k<8;k++){
                    f[k]=shrink(a[d][h^k],v)*inv;
                    if(!d)add(f[k]);else for(int l=0;l<=k;l++)add(f[k]*f[l].bar());
                }
            }
            assert(pos==3*ns);
        }
    }
    Probe(PS& P,int i,int j,int angles):P(P),i(i),j(j),angles(angles){
        assert(P.q==q&&P.bb[i]==q/2&&P.bb[j]==q/2);
        h1=1;while(eta(i,h1)==eta(j,h1))h1++;
        for(int k=0;k<2;k++){
            int d=k?j:i;
            goal[3*k]=128*P.aa[d]*P.bb[d];
            goal[3*k+1]=32*P.xx[d]*P.bb[d];
            goal[3*k+2]=-64*P.yy[d]*P.aa[d];
        }
        for(int k=0;k<7;k++){
            int u=P.max2[14+k],v=P.max2[7+k];
            int z=k==6?8*int(ll(q)*P.a[off+X5]/D)*int(q-ll(q)*P.a[off+Y5]/D):-16*P.xx[k]*P.yy[k];
            rem[k]=u; rem[7+k]=v;
            rem[14+k]=4*u+v+4*z; rem[21+k]=4*u+v-4*z;
        }
        fill(base,true);
        for(auto& r:P.out)if(r[i]||r[j]){
            Orbit x; x.r=r;
            init(x);pool.push_back(move(x));
        }
        sort(pool.begin(),pool.end(),[](const Orbit& a,const Orbit& b){return a.cost>b.cost;});
    }
    vector<int> ids;
    int valid(){
        for(int h:ids)fill(pool[h]);
        for(int t=0;t<3*ns;t++){
            Z v=base.sig[t];
            for(int h:ids)v=v+pool[h].sig[t];
            if(!v.div(m))return t<24?1:2;
        }
        return 0;
    }
    bool strong()const{
        for(auto& f:P.S.L)for(int k=0;k<8;k++){
            Z u=f[k]*4;
            for(int g=0;g<8;g++)if(eta(i,g)==eta(j,g))u=u-f[k^g];
            if(!u.div(16))return true;
        }
        return false;
    }
    int visited=0,limit=1500000,full=0,eq=0,lin=0,gam=0,sml=0,sol=0,cat=0;
    void visit(){
        full++;int allow=angles;bool small=ids.size()==2;
        for(int id:ids){
            auto& x=pool[id];
            if(abs(x.r[i])!=abs(x.r[j])||x.v)allow&=~1;
            if(x.r[i]&&x.v)allow&=~2;
            if(x.r[j]&&x.v)allow&=~4;
            small&=x.s==2&&abs(x.r[i])+abs(x.r[j])==4*q&&(!x.r[i]||!x.r[j]);
            int nz=0;for(int k=0;k<7;k++)if(x.r[14+k])nz++;
            small&=nz==1;
        }
        if(allow){eq++;return;}
        int test=valid();
        if(test==1){lin++;return;}
        if(test==2){gam++;return;}
        if(small&&strong()){sml++;return;}
        sol++;cat=small?2:ids.size()==1&&pool[ids.front()].s==8?8:ids.size()==2&&pool[ids.front()].s==4&&pool[ids.back()].s==4?4:1;
    }
    void rec(int first,OrbitCost left,Bounds cap){
        if(++visited>limit)return;int l=left[0]?0:3;
        if(!left[l]){visit();return;}
        for(int h=first;h<int(pool.size());h++){
            auto& x=pool[h];
            if(!x.cost[l]||x.cost[0]>left[0]||x.cost[3]>left[3])continue;
            auto u=left;
            for(int k=0;k<6;k++)u[k]-=x.cost[k];
            if((!u[0]&&(u[1]||u[2]))||(!u[3]&&(u[4]||u[5])))continue;
            bool ok=true;auto v=cap;
            for(int k=0;k<28;k++)if((v[k]-=x.cap[k])<0){ok=false;break;}
            if(!ok)continue;
            ids.push_back(h);rec(h,u,v);ids.pop_back();
            if(sol||visited>=limit)return;
        }
    }
    void solve(){rec(0,goal,rem);}
};
// Return true only on a proved exclusion. Retain a whole assignment if
// either enumeration passes the stated work limits.
struct Work {
   ll count[10]{},totals[4]{};
   Angles angles;
   Signatures signs;
   set<Profile> pending;
   set<Basis> orders;
   bool exclude(const Basis& B,const Spec& a,Vac& V,const vector<Class>& opts){
      count[0]++;
      int i=-1,j=-1,n=0;
      for(int l=0;l<6;l++){
         int t=a[off+A12+2*l],u=a[off+A12+2*l+1];
         if(t+u!=D)return false;
         if(l>=2&&u){
            if(2*u!=D)return false;
            if(!n++)i=l;else j=l;
         }
      }
      if(n!=2||2*a[off+T]-a[off+Y5]!=D)return false;
      count[1]++;
      Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
      Restrict R(H,B);
      if(R.fail){count[2]++;return true;}
      bool fits=false;
      for(auto& k:opts)if(R.A.contains(k.second)){fits=true;break;}
      if(!fits){count[3]++;return true;}
      int mask=signs.bits(R.A);
      PS P(a,4,0,S,B);
      int v=Active::val(P,i,j);Active A(P,i,j,1<<max(0,8-v/4));
      A.rec(20,0);
      if(A.calls>=A.stop||int(P.out.size())>=A.limit||
           (v>11&&P.out.size()>=2000)){count[4]++;return false;}
      Probe Q(P,i,j,angles.covers(a,mask));Q.solve();
      if(Q.visited>=Q.limit){count[5]++;return false;}
      if(Q.sol){count[6]++;return false;}
      count[7]++;
      totals[0]+=Q.eq;totals[1]+=Q.lin;totals[2]+=Q.gam;totals[3]+=Q.sml;
      return true;
   }
   bool keep(const Basis& B,const Spec& a,Vac& V,const vector<Class>& opts){
      if(exclude(B,a,V,opts))return false;
      pending.insert(profile(a));orders.insert(B);count[8]++;
      return true;
   }
   void report()const{
      cout<<"Paired filters";
      for(int t=0;t<9;t++)cout<<" "<<count[t];
      cout<<" profiles "<<pending.size()<<" orders "<<orders.size()<<endl;
      cout<<"Multisets in excluded assignments";
      for(ll t:totals)cout<<" "<<t;
      cout<<endl;
   }
};
}
#ifndef OCTMULTIFIVEPAIR_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V))P.keep(B,a,F.V,opts);
        }
    }
    c.report();F.report();
    fiveunits::Trace().check(F.single);
    W.report();P.report();
}
#endif
