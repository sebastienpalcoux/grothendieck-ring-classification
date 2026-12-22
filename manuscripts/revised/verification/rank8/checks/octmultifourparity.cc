// Two half columns of unequal parity, C++17 with assertions.
// Input prefix, base stream, four-modes records and flags, certificates.
// Last two arguments are output records and flags in the same format.
#define OCTMULTITWINS_INCLUDE
#include "octmultitwins.cc"
namespace unequal120{
using namespace twins120;
using twins120::Witness;using twins120::Datum;using twins120::Traits;using twins120::idx;
using twins120::Source;using twins120::Low;using twins120::XList;
static int wsgn(int m,int n,int l){
   int t=six120::C.masks[m].sig^((n&1)?six120::C.sigpi:0);
   int q=0;for(int g=0;g<8;g++)q+=sign(l,g)*((t>>g&1)?-1:1);
   return abs(q);
}
struct List8 {
   struct Item{F z;int m;};
   vector<Item> U;
   List8(){
      auto&C=six120::C;set<F>X;
      for(auto&[k,w]:C.H){
          F z;for(int i=0;i<8;i++)z[i]=int(k>>(4*i))&7;X.insert(normal(z,8));
      }
      assert(X.size()==512);
      for(int m=0;m<512;m++){
          auto&M=C.masks[m];if(!M.sig||M.sig==255)continue;
          auto t=power(residue(M.inv,8),47,8);
          for(auto&v:X){
             auto z=times2(t,v,8);
             if(tr(z)%8)continue;
             U.push_back({z,m});
          }
      }
   }
};
// Possible valuations, sign sums, and leading coefficients on one group.
struct Atom {
  int n=0;
  bool good=false;
  int p=7;
  // projected (J, sign contribution, leading)
  using V=array<int,3>;
  set<V>P;
};
struct AxisPool{
   Banks K;
   Basis E;
   const List8&W;
   struct Key{
      int c,m;
      F z;
      bool lead;
   };
   map<int,vector<Key>>M;
   map<pair<int,int>,set<int>>colors;
   map<F,Atom>data;
   map<F,bool>cache;
   AxisPool(const Basis&E,const List8&W):K(E),E(E),W(W){}
   const vector<Key>& vals(int n){
       auto[it,fresh]=M.try_emplace(n);
       auto&L=it->second;
       if(!fresh)return L;
       assert(n==0||n==4||n==8||n==12);
       if(n<=4){
          auto T=n?residue(half(power(rho,4,32)),16): ::one;
          for(auto&r:K.get(254,n)){
             auto z=times2(T,r.z,16);
             L.push_back({color(z),r.type,z,r.leading});
          }
       }else{
          int q=32>>(n/4);
          for(auto&v:W.U){
             bool ok=true;
             for(auto&w:E)if(pairing(v.z,w)%q){ok=false;break;}
             if(ok)L.push_back({color(v.z),v.m,v.z,!(v.m&1)});
          }
       }
       return L;
   }
   bool regular(const Datum&r,int i,int c){
      int n=r.n;
      auto[it,fresh]=colors.try_emplace(make_pair(n,i));
      auto&P=it->second;
      if(fresh){
         int l=label[i];
         for(auto&v:vals(n)){
            if(l==2&&!v.lead)continue;
            if(wsgn(v.m,n,l))continue;
            auto j=radical(v.z);
            int y=gcd(j[idx[l]]*(1<<(n/4)),16);
            for(auto&z:K.get(0,0)){
                if(gcd(z.j[idx[l]],16)==y){P.insert(v.c);break;}
            }
         }
      }
      return P.count(c);
   }
   Atom& get(const Datum&r,int i,int k){
      int n=r.n,c=color(four120::Space::cv(four120::Pair::shrink(local_row(r.x)[0],n)));
      F key{i,k,r.s,r.mask,n,r.t[i],r.t[k],c};
      auto[it,fresh]=data.try_emplace(key);
      auto&S=it->second;if(!fresh)return S;
      S.n=data.size();int a=r.t[i]/2;
      if(r.s==8){
         S.good=regular(r,i,c);return S;
      }
      if(r.s==1){
         assert(n%4==2);
         S.good=true;
         S.P.insert({min(128,4*a*(1<<(n/4))),a,1});return S;
      }
      S.p=min(7,4+n/4+ord2(r.s*a));
      for(auto&z:K.get(r.mask,n))if(z.c==c){
         if((wsgn(z.type,n,label[i])*r.s*a)%8)continue;
         S.P.insert({gcd((1<<S.p),r.s*a*z.j[idx[label[i]]]),wsgn(z.type,n,label[i])*r.s*a/8,int(z.leading||i!=2)});
      }
      S.good=!S.P.empty();return S;
   }
   bool yes(const vector<const Atom*>&A,int i){
      if(A.size()==1&&A.front()->P.empty())return true;
      F key{};
      int j=0,p=7;
      for(auto a:A){key[j++]=a->n;p=min(p,a->p);}
      sort(key.begin(),key.end());
      auto[it,first]=cache.try_emplace(key,false);if(!first)return it->second;
      int R=1<<p;
      using V=Atom::V;
      set<V>S{{R,0,0}};
      for(auto z:A){
         set<V>T;
         for(auto&u:z->P)for(auto&v:S){
            int b=min(R,u[0]);
            for(int j=1;j>=-1;j-=2){
               V w{min(v[0],b),abs(v[1]+j*u[1]),v[2]|u[2]};
               if(v[0]!=b||b==R)T.insert(w);
               else for(w[0]*=2;w[0]<=R;w[0]*=2)T.insert(w);
            }
         }
         S.swap(T);
      }
      for(auto&z:K.get(0,0))if(S.count({gcd(8*z.j[idx[label[i]]],R),0,1}))it->second=true;
      return it->second;
   }
};
}
namespace unequal120{
struct Extra {
   F z{};int p{},r{};
};
struct Fig{
   array<adj120::Mat3,7> g;
   int v,L;
   const Traits&t;
   Fig(const Traits&t,const LowRecord&r):v(r.p[9]/2048),L(r.p[7]/2048),t(t){
      for(int i=0;i<6;i++){
         ll B=t.b[i],A=32-B,X=t.X[i],Y=t.Y[i];
         g[i]={8*(32*A-X*X),32*(32*B-Y*Y),128*A*B,-16*X*Y,32*B*X,-64*A*Y};
      }
      ll x=t.X[6]; assert(L==0||v+L==32);
      g[6]={t.xn[6],8*(1024-32*L-v*v),0,8*x*(32-v),0,0};
   }
   static bool off(int n,const F&z){
      auto a=local_row(z);
      return PS::sval(a[0])>=n+2&&PS::sval(a[4])>=n+2;
   }
   static bool can(const Datum&r){
      for(int g=0;g<8;g++){
          int k=0;for(int i=2;i<6;i++)k+=sign(g,label[i])*r.t[i];
          if(k&&4*(3+ord2(abs(k)))<r.n+2)return false;
      }
      return true;
   }
   bool apply(const Datum&r,const Extra&x){
      for(int i=0;i<7;i++){
         g[i].sub(r.s,r.x[i],x.z[i],i==0?x.p:i==1?x.r:32*r.t[i]);
         if(!g[i].psd())return false;
      }
      return true;
   }
};
// Restore the lower coordinates for one representative.
struct Restore{
   static constexpr int m=System::m;
   const Fig&t;
   const Datum&r;
   vector<Extra> R;
   Extra e;
   Tri<21>T{m};
   int p[21]{7,8,13,12,11,10,9,14,15,20,6,5,4,3,2,1,0,19,18,17,16};
   array<U,21>vals{};
   Restore(const Low&base,const Fig&g,const Datum&r):t(g),r(r){
      if(!Fig::can(r))return;
      auto u=base;
      for(int i=0;i<7;i++)if(!(r.mask>>label[i]&1))for(int j=0;j<3;j++)u.vanish(i+7*j);
      for(auto&row:u.T.A){
         System::Row v{};for(int i=0;i<21;i++)v[i]=row[p[i]];if(g.L){v[2]+=2*v[9];v[9]=0;}T.add(v);
      }
      T.reduce();
      for(int j=9;j<21;j++)vals[j]=p[j]>=14?32*r.t[p[j]-14]:r.x[p[j]];
      run(8);
   }
   void run(int j){
      if(j==6){
         F a{e.p,e.r};if(!t.L&&!Fig::off(r.n,a))return;
      }
      if(j<0){
         if(Fig::off(r.n,e.z))R.push_back(e);return;
      }
      auto&w=T.A[j];U v=0;for(int i=j+1;i<21;i++)v-=w[i]*vals[i];
      v&=m-1;if(v%w[j])return;
      int i=p[j]%7;
      auto h=t.g[i];
      int bound=isqrt((j>=7?h.uu:h.zz)/r.s);
      int step=m/w[j],k=v/w[j];
      for(int b=-bound+rem2(k+bound,step);b<=bound;b+=step){
          if(j>=7){
             if(j==7)e.p=b;else e.r=b;
          }else{
             e.z[i]=b;
             auto y=h;y.sub(r.s,r.x[i],b,i==0?e.p:i==1?e.r:32*r.t[i]);if(!y.psd())continue;
          }
          vals[j]=b;
          run(j-1);
      }
   }
};
}

namespace unequal120{
// Eight fixed linear combinations of the local moments.
struct Pack {
    using U64=uint64_t;
    static constexpr U64 lo=0x003f003f003f003fULL;
    static constexpr U64 m=0x007f007f007f007fULL;
    U64 a=0,b=0;
    bool operator<(const Pack&z)const{return tie(a,b)<tie(z.a,z.b);}
    bool operator==(const Pack&z)const{return a==z.a&&b==z.b;}
    Pack operator+(const Pack&z)const{return {(a+z.a)&m,(b+z.b)&m};}
    Pack operator-(const Pack&z)const{return {(a+m+lo64-z.a)&m,(b+m+lo64-z.b)&m};}
    static constexpr U64 lo64=0x0001000100010001ULL;
    Pack half()const{return {a&lo,b&lo};}
    void add(Pack y,int v){a=(a+(v&127)*y.a)&m;b=(b+(v&127)*y.b)&m;}
    Pack(){}
    Pack(U64 a,U64 b):a(a),b(b){}
    Pack(const Witness&y){
       static Pack W[2][4][7][4];
       static bool ready=false;
       if(!ready){
          U c=64327;
          for(auto&r:W)for(auto&h:r)for(auto&v:h)for(auto&g:v){
             for(int k=0;k<4;k++){
                c=c*1664525u+1013904223u;g.a=g.a*65536+(c>>25);
                c=c*1664525u+1013904223u;g.b=g.b*65536+(c>>25);
             }
          }
          ready=true;
       }
       for(int r=0;r<4;r++)for(int h=0;h<7;h++)for(int l=0;l<4;l++){
          add(W[0][r][h][l],2*y.f[r][h][l]);add(W[1][r][h][l],y.g[r][h][l]);
       }
    }
};
struct Block{

   const Datum*r;
   int q,p;
   int cost,other,tx,ty,xc;
   bool mismatch;
   Pack a;
   F norm{};
   Block(const Datum&t,int i,int j,const Witness&zero):r(&t),q(i),p(j){
      cost=t.s*t.t[i]*t.t[i]/4;other=t.s*t.t[j]*t.t[j]/4;
      assert(cost>0&&cost<=8);
      tx=t.s*t.t[i]*t.x[i];
      ty=t.s*t.t[j]*t.x[j];
      xc=t.s*t.x[i]*t.x[i];
      mismatch=(t.t[i]+t.t[j])%4;
      for(int q=2;q<=5;q++)norm[q]=t.s*t.t[q]*t.t[q];
      auto y=zero;
      auto C=local_row(t.x);
      for(auto&v:C)v=four120::Pair::shrink(v,t.n);
      int seen=0,c=0;
      for(int g=0;g<8;g++){
         if((seen>>g)&1)continue;
         c++;
         for(int h=0;h<8;h++){
            bool ok=true;for(int l=1;l<=7;l++)if(((t.mask>>l)&1)&&sign(l^label[i],h)<0)ok=false;
            if(ok)seen|=1<<(g^h);
         }
         for(int l=0;l<4;l++){
            int w=0;
            for(int b=2;b<6;b++)w+=sign(label[b],g^eps(l))*t.t[b];
            y.point(l,sign(label[i],g)*w*t.t[i]/2,C,g);
         }
      }
      assert(c==t.s);a=Pack(y);
   }
};
struct Half{
   Pack hash;
   int tx=0,ty=0,xc=0,other=0;
   F norm{};
   int len=0;
   int who[4]{};
   bool mismatch=false;
   void add(const Block&r,int j){
       hash=hash+r.a;tx+=r.tx;ty+=r.ty;xc+=r.xc;other+=r.other;norm=norm+r.norm;
       assert(len<4);who[len++]=j;mismatch=mismatch||r.mismatch;
   }
};
struct Link{
   using Key=array<int,8>;
   using IDs=vector<Key>;
   using Main=pair<IDs,Pack>;
   map<Main,set<IDs>>A;
   void save(IDs c,IDs d,Pack hash){
      sort(c.begin(),c.end());sort(d.begin(),d.end());
      A[{c,hash}].insert(d);
   }
   static int comp(const IDs&u){
      if(u.empty())return 0;
      if(u.size()==1&&u[0][0]==8)return 8;
      for(auto&r:u)if(r[3]==4||r[4]==4)return 2;
      return 4;
   }
};
struct Axis{

   const Low&u;
   const Fig&Q;
   map<int,int>nt;
   AxisPool&Pool;vector<Atom*>atoms;
   using Hash=pair<Pack,int>;
   vector<Block>L;
   vector<Datum>R;
   vector<Half>B;
   map<Hash,vector<int>> M;
   int i,j;
   Pack target;
   const Traits&t;
   Axis(const Traits&t,const Low&u,int i,int j,AxisPool&P,const Fig&F):u(u),Q(F),Pool(P),i(i),j(j),t(t){
      Witness zero(t,0);
      target=(Pack()-Pack(zero)).half();
      for(auto&v:zero.f)for(auto&w:v)for(int&x:w)x=0;
      for(auto&v:zero.g)for(auto&w:v)for(int&x:w)x=0;
      XList X(t,i);X.generate(u);R.swap(X.rows);
      for(auto&r:R){
         if(r.s==2&&r.mask==6&&r.t[2]==4&&j==4&&i==2)continue;
         auto&b=P.get(r,i,j);if(!b.good)continue;atoms.push_back(&b);
         L.emplace_back(r,i,j,zero);
      }
      rec(Half(),0,4);
      for(auto&x:B){
         auto it=M.find({(target-x.hash).half(),t.xt[i]-x.tx});if(it==M.end())continue;
         for(int k:it->second)join(x,B[k]);
      }
   }
   Link plans;
   void save(const Half&x,const Half&y){
      Link::IDs C,D;
      int q=i==2?j:i;
      for(auto z:{&x,&y})for(int h=0;h<z->len;h++){
         auto&r=*L[z->who[h]].r;
         int c=color(four120::Space::cv(four120::Pair::shrink(local_row(r.x)[0],r.n)));
         Link::Key X{r.s,r.mask,r.n,abs(r.t[2]),abs(r.t[q]),0,0,c};
         for(int a=2,g=5;a<6;a++)if(a!=2&&a!=q)X[g++]=abs(r.t[a]);
         (r.t[2]&&r.t[q]?C:D).push_back(X);
      }
      plans.save(move(C),move(D),x.hash+y.hash);
   }
   void join(const Half&x,const Half&y){
      if(x.len&&y.len&&x.who[0]>y.who[0])return;
      if(x.xc+y.xc>t.xn[i]||x.other+y.other>8)return;
      if(x.other+y.other==8&&x.ty+y.ty!=t.xt[j])return;
      for(int q=2;q<6;q++)if(x.norm[q]+y.norm[q]>t.tn[q])return;
      if(!x.mismatch&&!y.mismatch&&x.other+y.other==8)return;
      vector<const Atom*>S;for(auto a:{&x,&y})for(int b=0;b<a->len;b++)S.push_back(atoms[a->who[b]]);if(!Pool.yes(S,i))return;

      for(auto a:{&x,&y})for(int b=0;b<a->len;b++){
         int j=a->who[b];auto [it,fresh]=nt.try_emplace(j);
         if(fresh){
            Restore z(u,Q,*L[j].r);it->second=z.R.size();
         }
         if(!it->second)return;
      }
      save(x,y);
   }
   void rec(Half v,int st,int rem){
      if(rem==0){
         if(v.other<=8&&v.xc<=t.xn[i]){
            M[{v.hash.half(),v.tx}].push_back(B.size());B.push_back(v);
         }
         return;
      }
      for(int k=st;k<(int)L.size();k++){
         auto&r=L[k];int w=r.cost;
         if(w>rem){
             if(w==8&&rem==4&&r.tx==t.xt[i]&&r.a.half()==target){
                Half x;x.add(r,k);join(x,Half());
             }
             continue;
         }
         auto x=v;x.add(r,k);rec(x,k,rem-w);
      }
   }
};
}
namespace unequal120{
struct CertificatesU{
    set<twins120::Data> entries,used;
    CertificatesU(const char*path){
       ifstream f(path);assert(f);
       for(int i=0;i<4;i++){
          twins120::Data a;
          for(int&v:a)f>>v;
          for(int k=0;k<16;k++){ll val;f>>val;}
          assert(f&&entries.emplace(a).second);
       }
       string line;assert(!(f>>line));
    }
    void require(const Traits&t,const LowRecord&r){
       const auto&p=r.p;
       assert(!p[7]&&p[9]%4096==0&&p[10]%2048==0&&p[11]%2048==0&&p[8]%2048==0);
       twins120::Data a{};int n=0;
       a[n++]=16+p[9]/4096;
       for(int j=0;j<6;j++){a[n++]=32-t.b[j];a[n++]=t.b[j];}
       for(int i:{11,9,10,8})a[n++]=p[i]/2048;
       assert(n==17&&entries.count(a));
       used.emplace(a);
    }
};
using Shapes=set<array<int,3>>;
Shapes check(const LowRecord&r,int k,const Traits&t,const Low&u,AxisPool&P){
    Fig Q(t,r);
    Axis X(t,u,2,k,P,Q);
    if(X.plans.A.empty())return {};
    Axis Y(t,u,k,2,P,Q);
    Pack target;target.add(Pack(Witness(t,2^label[k])),-2);
    Shapes shapes;
    for(auto&[main,L]:X.plans.A){
       auto&[tag,h]=main;
       auto it=Y.plans.A.find({tag,target-h});
       if(it==Y.plans.A.end())continue;
       auto&C=tag;
       for(auto&D:L)for(auto&E:it->second){
          bool ok=true,odd=false;for(int i:{5,6}){
             int m=0;for(const Link::IDs*S:{&C,&D,&E})for(auto&a:*S){
               m+=a[0]*a[i]*a[i];if((a[3]+a[4])%4)odd=true;
             }
             if(m>24)ok=false;
          }
          if(ok&&odd)shapes.insert({Link::comp(C),Link::comp(D),Link::comp(E)});
       }
    }
    return shapes;
}
void run(const char*prefix,const char*base,const char*records,const char*flags,
         const char*cert,const char*dst,const char*outflags){
 Source A(prefix,base);List8 W;map<int,AxisPool>B;
 CertificatesU C(cert);
 ifstream in(records,ios::binary),bits(flags,ios::binary);assert(in&&bits);
 ofstream out(dst,ios::binary),marks(outflags,ios::binary);assert(out&&marks);
 Signed b;A.A.clear();while(b.read(in))A.A.push_back(b);
 assert(in.eof()&&A.A.size()==19692);
 int total=0,tested[8]{},kept[8]{};
 map<array<int,4>,int> SH;
 set<int>pr,ord;
 set<Basis>lat;
 for(int j=0;j<int(A.A.size());j++){
    auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
    int m=bits.get();assert(m>0&&m<64);
    if(m&16){
       auto b=mass(r);assert(b[2]==16);
       int k=-1;for(int i=3;i<6;i++)if(b[i]==16)k=i;
       assert(k>2);int l=label[k];tested[l]++;
       int e=A.index(j,3);assert(e>=0);
       auto u=A.system(e,j);Traits t(r,a,3);t.tighten(u);
       assert(exact(u,4|(1<<k))<7);
       if(l==3)C.require(t,r);
       auto&P=B.try_emplace(e,A.R.E[e],W).first->second;
       auto S=check(r,k,t,u,P);
       if(S.empty())m-=16;
       else{
          kept[l]++;
          for(auto&a:S)SH[{l,a[0],a[1],a[2]}]++;
       }
    }
    if(!m)continue;
    a.write(out);marks.put(char(m));total++;pr.insert(a.pos);ord.insert(r.id);lat.insert(r.E);
 }
 assert(bits.get()==EOF&&C.used==C.entries);
 out.close();marks.close();assert(out&&marks);
 for(int i:{3,6,7})cout<<"Unequal "<<i<<" "<<tested[i]<<" "<<kept[i]<<endl;
 for(auto&[v,n]:SH)cout<<"Shape "<<v[0]<<" "<<v[1]<<v[2]<<v[3]<<" "<<n<<endl;
 cout<<"Ending "<<total<<" "<<pr.size()<<" "<<ord.size()<<" "<<lat.size()<<endl;
}
}
#ifndef OCTMULTIUNEQUAL_INCLUDE
int main(int argc,char**argv){
    assert(argc==8);
    unequal120::run(argv[1],argv[2],argv[3],argv[4],argv[5],argv[6],argv[7]);
}
#endif
