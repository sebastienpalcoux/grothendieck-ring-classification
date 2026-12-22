// Conductor 120, valuation seven. Common supports after octmultimatchangle.
// Arguments: catalog, signed records, input shape bits, output shape bits.
// The latter keeps exactly one two-byte mask per input, zeros included.
#define OCTMULTIWEIGHTS_INCLUDE
#include "octmultiweights.cc"
namespace matchgram120 {
using namespace weights120;
using mirror120::Key;
using mirror120::Value;
using mirror120::Block;
using mirror120::Weight;
using mirror120::Profile;
using edge120::System;
using four120::PS;
using four120::Tri;
using A4=array<int,4>;

// First keep individual x rows and match pairs by the signed sums and
// local ratio moments. Here h=3,9 codes a companion 3,7 respectively.
// A row type t is 32 times the stabilizer generator plus the valuation.
struct Local{
 int t;F x;
};
struct Part {
    Block block;
    Key key;
    F cost;
    int a,b;
};
struct Rows{
    int h,i,j,u,v;
    vector<Local> rows;
    map<Key,vector<Part>> halves;
    Rows(int H,const LowRecord&r,const Basis&O,const map<F,int>&X):h(H){
       tie(i,j)=labels(h);u=indexof(i);v=indexof(j);
       F maxx{};
       for(auto&[x,k]:X){
          Profile p(r,i,j,x);
          for(int m=0;m<7;m++)maxx[m]=max(maxx[m],p.limit[m]);
       }
       System P;P.parity(O,r.E);P.known(r.p);
       vector<Part> small;
       for(int g=0;g<8;g++)if(sign(i^j,g)>0){
          RowSearch T(P,i,j,g);
          T.run([&](F x,const Mat&c,int n){
             if(n!=4&&n!=6&&n!=8&&n!=12)return;
             if(!g&&n!=6)return;
             // The remaining representative in H reverses all
             // nonactive signs at once for a group of four.
             if(g)for(int l=0;l<7;l++)if(l!=u&&l!=v&&x[l]){
                if(x[l]<0)return;
                break;
             }
             int s=mirror120::size(g)/2;
             Part a{};a.a=int(rows.size());a.b=-1;
             a.key.x=s*x[u];a.key.y=s*x[v];
             for(int l=0;l<7;l++){a.cost[l]=s*x[l]*x[l];if(a.cost[l]>maxx[l])return;}
             rows.push_back({g*32+n,x});
             a.block.set(c,g,i,j,n);a.key.v=a.block.sum;
             if(g)halves[a.key].push_back(a);else small.push_back(a);
          });
       }
       for(auto&x:small)for(auto&y:small)if(y.a<=x.a){
           Part a{};a.a=x.a;a.b=y.a;a.key=x.key.plus(y.key);a.cost=x.cost+y.cost;
           a.block.row[0]=x.block.row[0];a.block.row[1]=y.block.row[0];halves[a.key].push_back(a);
       }
    }
    template<typename Fn>void each(const Profile&p,int tag,Fn fn)const{
       static const Weight W;auto ss=shapes(h);
       for(auto&[t,A]:halves){
          Key z=p.t.minus(t);if(z<t)continue;
          auto b=halves.find(z);if(b==halves.end())continue;
          for(auto&x:A)if(p.ok(x.cost))for(auto&y:b->second)if(p.ok(x.cost+y.cost)){
             vector<int> a={rows[x.a].t,rows[y.a].t};
             if(x.b>=0)a.push_back(rows[x.b].t);
             if(y.b>=0)a.push_back(rows[y.b].t);
             sort(a.begin(),a.end());
             auto it=find(ss.begin(),ss.end(),a);if(it==ss.end())continue;
             int k=it-ss.begin();if(!(tag>>k&1))continue;
             array<Value,4> z={x.block.row[0],x.block.row[1],y.block.row[0],y.block.row[1]};
             if(!W.good(p,z))continue;
             if(fn(k,x,y,z))return;
          }
       }
    }
};

// Restore z and u by triangular elimination. The first six unknowns
// in the new order are the three free z coordinates at 5,12,60,
// u at 12,60 and the z coordinate of the companion.
constexpr int ptr[]={12,13,3,5,4,6};
struct Lift {
 F x,z,u;
 int n,s,h,j;
 int q()const{return j==3?4:5;}
};
struct Freedom: System{
 int h,s,j,q;
 Tri<21> P{m};
 vector<int> order;
 F x{},z{},u{},bx{},bz{},bu{};
 vector<Lift> full;
 Freedom(const System&T,const LowRecord&r,int mask,int h):System(T),h(h),s(h?4:2),j(mask==3?3:7),q(mask==3?4:5){
    int allow=mirror120::mask(2,j,h);
    for(int a=0;a<7;a++){
       int b=a==6?0:r.p[ptr[a]]/2048;
       bx[a]=isqrt((a==6?4608:256*(32-b))/s);
       bz[a]=isqrt((a==6?8192:1024*b)/s);
       bu[a]=isqrt(128*b*(32-b)/s);
       if(!(allow>>label[a]&1))for(int t=0;t<3;t++)vanish(a+7*t);
    }
    order={13,7,8,14,15,7+q,9};
    for(int a=7;a<21;a++)if(find(order.begin(),order.end(),a)==order.end())order.push_back(a);
    assert(order.size()==14);
    for(int a=6;a>=0;a--)order.push_back(a);
    for(auto&v:this->T.A){
        Row w{};for(int a=0;a<21;a++)w[a]=v[order[a]];P.add(w);
    }
    P.reduce();
    u[2]=u[q]=64;z[2]=32;
 }
 void setup(const Local&l){
    x=l.x;
    int a[21]={};
    for(int k=0;k<21;k++)a[k]=order[k]<7?x[order[k]]:order[k]<14?z[order[k]-7]:u[order[k]-14];
    full.clear();rec(13,a,l.t&31);
 }
 void rec(int k,int*a,int n){
    if(k<0){

       F w{};w[0]=u[0];w[1]=u[1];
       for(auto&v:{z,w}){
          auto p=local_row(v);
          if(PS::sval(p[0])<=n||PS::sval(p[4])<=n)return;
       }
       full.push_back({x,z,u,n,s,h,j});return;
    }

    auto&r=P.A[k];U v=0;for(int l=k+1;l<21;l++)v-=r[l]*U(a[l]);
    if(k>=6&&k<14){
       if((v-U(a[k])*r[k])&(m-1))return;
       rec(k-1,a,n);return;
    }
    v&=m-1;
    if(v%r[k])return;
    int d=m/r[k],i=order[k],b=i<7?bx[i]:i<14?bz[i-7]:bu[i-14];
    for(int y=-b+rem2(b+int(v/r[k]),d);y<=b;y+=d){
       (i<7?x[i]:i<14?z[i-7]:u[i-14])=y;
       a[k]=y;rec(k-1,a,n);
    }
 }
};

// Subtract the Gram contributions of whole groups, starting with
// induction already removed. Only the indicated five modes are needed.
struct Mat3{
   ll xx,zz,uu,xz,xu,zu;
   bool sub(int s,int x,int z,int u){
       xx-=s*x*x;zz-=s*z*z;uu-=s*u*u;
       xz-=s*x*z;xu-=s*x*u;zu-=s*z*u;
       if(min({xx,zz,uu})<0)return false;
       if(xx*zz<xz*xz||xx*uu<xu*xu||zz*uu<zu*zu)return false;
       return xx*zz*uu+2*xz*xu*zu>=xx*zu*zu+zz*xu*xu+uu*xz*xz;
   }
};
struct Gram{
   Mat3 g[7];
   Gram(const LowRecord&r,const Signed&a){
       for(int i=0;i<6;i++){
          ll B=r.p[ptr[i]]/2048,A=32-B,X=a.xy[i],Y=a.xy[i+6];
          g[i]={8*(32*A-X*X),32*(32*B-Y*Y),128*A*B,-16*X*Y,32*B*X,-64*A*Y};
       }
       ll v=r.p[9]/2048,t=(32+v)/2,x=r.p[8]/2048;
       g[6]={4*32*(t+x)-8*x*x,8*(1024-v*v),0,8*x*(32-v),0,0};
   }
   bool sub(const Lift&z){
       for(int i:{z.q(),2,0,1,6})if(!g[i].sub(z.s,z.x[i],z.z[i],z.u[i]))return false;
       return true;
   }
};
// A fixed linear map to (Z/32)^8. Non-square rows are doubled.
// Any collisions only relax a necessary test. Each entry occupies
// a separate byte, and all intermediate byte sums are at most 248.
using Hash=uint64_t;
constexpr Hash mask5=0x1f1f1f1f1f1f1f1full;
constexpr Hash plus5=0x2020202020202020ull;
Hash sum(Hash a,Hash b){return (a+b)&mask5;}
Hash sub(Hash a,Hash b){return (a+plus5-b)&mask5;}
Hash mulh(Hash a,int m){assert(m>=0&&m<=8);return (a*m)&mask5;}
struct Hasher{
  Hash s=0;
  constexpr static int L=8*5*4*2;
  struct Init{
      array<array<Hash,32>,L> table;
      Init(){
         U z=79232;
         for(auto&t:table){
            Hash a=0;
            for(int k=0;k<8;k++){
               z=z*1664525+1013904223;a=a*256+(z>>27);
            }
            t[0]=0;for(int i=1;i<32;i++)t[i]=sum(t[i-1],a);
         }
      }
  };
  void push(int k,Z x){
      static const Init h;
      auto b=&h.table[4*k];
      s+=(b[0][x.a&31]+b[1][x.b&31]+b[2][x.c&31]+b[3][x.d&31]);
      s&=mask5;
  }
  static Hash gram(const Mat&c,int n,const Mat&z,int g){
     Z v=four120::Pair::shrink(c[g],n).inv();
     Z f=v*v.bar();
     Z a[3]{};
     for(int k=0;k<3;k++)a[k]=v*four120::Pair::shrink(c[g^(1<<k)],n);
     Hasher d;
     for(int r:{0,4}){
        Z t=f*four120::Pair::shrink(z[g^r],n).bar();
        for(int j=0;j<8;j++){
           Z y=four120::Pair::shrink(z[g^j],n)*t;
           int m=5*(j+2*r);
           d.push(m,y*2u);d.push(m+1,y*y);
           for(int k=0;k<3;k++)d.push(m+2+k,a[k]*y*2u);
        }
     }
     return d.s;
  }
  static Hash ratios(const Mat&c,int n,int g){
     Z v=four120::Pair::shrink(c[g],n).inv();
     Z a[8];Hasher t;int r=0;
     for(int i=0;i<8;i++)a[i]=v*four120::Pair::shrink(c[g^i],n);
     for(int i=1;i<8;i++)for(int k=0;k<=i;k++)
        t.push(r++,a[i]*a[k]*U(i==k?1:2));
     return (t.s<<32)|(t.s>>32);
  }
  static Hash group(const Mat&c,int n,const Mat&z,int g,const Mat&q,const Mat&v){
     auto p=sum(gram(c,n,z,g),ratios(c,n,g));
     if(n<=4){
       bool ok=true;
       for(auto&s:q)if(!s.div(8))ok=false;
       if(ok)return p;
     }
     auto a=gram(c,n,q,g),b=gram(c,n,v,g);
     return sum(p,sum((a<<8)|(a>>56),(b<<24)|(b>>40)));
  }
  static Hash each(const Lift&l,int g){
     auto c=local_row(l.x),z=local_row(l.z);
     F u{};u[0]=l.u[0];u[1]=l.u[1];
     auto q=local_row(u);Mat v{};
     for(int i=0;i<8;i++)v[i]=Z{U(16*(sign(2,i)+sign(l.j,i)))};
     return group(c,l.n,z,g,q,v);
  }
  static pair<Hash,Hash> wanted(const LowRecord&r,const Signed&a,int j){
     auto c=local_row(column(r,a));
     F z{};
     for(int i=0;i<6;i++)z[i]=2*a.xy[i+6];
     z[6]=r.p[9]/2048;z[7]=32;
     auto b=local_row(z);Hash s=0,u=0;
     for(int g=0;g<8;g++){
        assert(!c[g].pos()&&b[g].div(2));
        if(sign(2^j,g)<0)continue;
        auto h=sum(gram(c,0,b,g),ratios(c,0,g));
        s=sum(s,h);if(!g)u=h;
     }
     return {sub(mulh(u,8),s),sub(s,mulh(u,4))};
  }
};
struct Pick{
   int z;Hash sig;
   bool operator<(const Pick&b)const{return tie(z,sig)<tie(b.z,b.sig);}
};
struct Entry{
   Lift r;
   Hash a,b;
   bool ready=false;
   void prepare(){
      if(ready)return;
      ready=true;
      a=Hasher::each(r,0);b=0;
      if(!r.h)return;
      for(int g=1;g<8;g++)if(sign(g,2^r.j)>0&&g<(g^r.h)){
        b=Hasher::each(r,g);return;
      }
      assert(false);
   }
};
struct Half {
   Entry *a,*b;
   Hash w0,w1;
   bool sub(Gram&g)const{return g.sub(a->r)&&(!b||g.sub(b->r));}
};
// Translated weight equations on the four positions in A.
// All matrix entries have been increased by four for packing.
struct Pattern{
    using P=array<int,6>;
    vector<P> four,ind;
    vector<A4> row;
    Pattern(){
       for(int m=-2;m<=2;m++)for(int a=-3;a<=3;a++)for(int c=-3;c<=3;c++)for(int e=-3;e<=3;e++){
          int b=m-a,d=-m-c,f=m-e;
          if(a*a+b*b+c*c+d*d>12||e*e+f*f+c*c+d*d>12)continue;
          P p={a+4,b+4,c+4,d+4,e+4,f+4};
          four.push_back(p);if(c==d)ind.push_back(p);
       }
       row=Weight{}.r;
    }
    bool test(int k,const Half&a,const Half&b,Hash d)const {
       Hash x=a.w0,y=a.w1,z=b.w0,w=b.w1,t=sum(d,mulh(sum(sum(x,y),sum(z,w)),4));
       if(!d)return true;
       if(!k){
          for(auto&p:row)if(sum(sum(mulh(x,p[0]),mulh(y,p[1])),sum(mulh(z,p[2]),mulh(w,p[3])))==t)return true;
          return false;
       }
       Hash v=sub(sum(x,y),sum(z,w)),u=mulh(d,2);
       if(u&&v!=u&&sub(0,v)!=u&&mulh(v,2)!=u&&sub(0,mulh(v,2))!=u)return false;
       for(auto&p:(k<=2?ind:four)){
          auto [a,b,c,e,f,g]=p;
          if(sum(sum(mulh(x,a),mulh(y,b)),sum(mulh(z,c),mulh(w,e)))!=t)continue;
          if(sum(sum(mulh(x,b),mulh(y,a)),sum(mulh(z,e),mulh(w,c)))!=t)continue;
          if(sum(sum(mulh(x,c),mulh(y,e)),sum(mulh(z,f),mulh(w,g)))!=t)continue;
          if(sum(sum(mulh(x,e),mulh(y,c)),sum(mulh(z,g),mulh(w,f)))!=t)continue;
          return true;
       }
       return false;
    }
};
struct Match {
    const LowRecord&r;const Rows&L;
    map<int,Freedom> freedom;
    map<int,vector<Entry>> full;
    System base;
    using Pair=pair<int,int>;
    Match(const LowRecord&r,const Rows&L,const Basis&O):r(r),L(L){
       base.parity(O,r.E);base.known(r.p);
    }
    vector<Entry>& store(int m){
       auto[it,fresh]=full.try_emplace(m);if(!fresh)return it->second;
       auto&l=L.rows[m];auto&u=freedom.try_emplace(l.t>>5,base,r,L.h,l.t>>5).first->second;
       u.setup(l);
       for(auto&v:u.full)it->second.push_back({v});
       return it->second;
    }
    using Cases=map<Pick,vector<Half>>;
    map<int,vector<Entry*>> good;
    map<Pair,Cases> buckets;
    vector<Entry*>& usable(int m,const Gram&g){
       auto[it,fresh]=good.try_emplace(m);if(!fresh)return it->second;
       for(auto&e:store(m)){
          auto Q=g;if(!Q.sub(e.r))continue;
          e.prepare();it->second.push_back(&e);
       }
       return it->second;
    }
    Cases& bucket(const Part&p,const Gram&g){
       auto[it,fresh]=buckets.try_emplace(Pair{p.a,p.b});if(!fresh)return it->second;
       auto&A=usable(p.a,g);
       if(p.b<0){
          for(auto e:A)it->second[{e->r.z[L.v],sum(e->a,e->b)}].push_back({e,nullptr,e->a,e->b});
       }else{
          auto&B=usable(p.b,g);
          for(auto e:A)for(auto f:B){
             auto Q=g;if(!Q.sub(e->r)||!Q.sub(f->r))continue;
             int t=e->r.z[L.v]+f->r.z[L.v];
             if(t%2)continue;
             it->second[{t/2,sum(e->a,f->a)}].push_back({e,f,e->a,f->a});
          }
       }
       return it->second;
    }
    int test(const Signed&a,int tags){
       buckets.clear();good.clear();
       int mask=0;static const Pattern pattern;
       auto x=column(r,a);Profile p(r,L.i,L.j,x);Gram g(r,a);
       auto [key,d]=Hasher::wanted(r,a,L.j);
       int target=-4*a.xy[L.v+6];
       L.each(p,tags,[&](int k,const Part&b,const Part&c,const array<Value,4>&w){
           if(mask>>k&1)return false;
           auto&X=bucket(b,g);if(X.empty())return false;
           auto&Y=bucket(c,g);if(Y.empty())return false;
           for(auto&[e,A]:X){
               auto it=Y.find({target-e.z,sub(key,e.sig)});if(it==Y.end())continue;
               for(auto&v:A){
                  auto q=g;if(!v.sub(q))continue;
                  for(auto&z:it->second){
                     auto t=q;if(!z.sub(t))continue;
                     if(!pattern.test(k,v,z,d))continue;
                     mask|=1<<k;return mask==tags;
                  }
               }
           }
           return false;
       });
       return mask;
    }
};

struct Item { Signed a; int input,output=0; };
void run(const char*prefix,const char*signs,const char*shapes,const char*dest){
   low120::init();
   auto O=basefour::orders(5,0);
   auto L=catalog(prefix);
   vector<Item> items;
   map<int,vector<int>> input;
   ifstream f(signs,ios::binary),d(shapes,ios::binary);
   assert(f&&d);
   Signed a;
   while(a.read(f)){
      int b=d.get(),c=d.get();assert(b>=0&&c>=0);
      int t=b+256*c;assert(t>0&&t<1024);
      input[a.pos-1].push_back(int(items.size()));
      items.push_back({a,t});
   }
   assert(f.eof()&&d.get()<0&&d.eof()&&items.size()==329567);
   assert(input.size()==1449);
   for(auto&[p,I]:input){
      auto&r=L.at(p);int h=pairmask(r);assert(h==3||h==9);
      auto&B=O.at(r.id);
      map<F,int> X;
      for(int a:I)X[column(r,items[a].a)]|=items[a].input;
      Rows l(h,r,B,X);
      Match M(r,l,B);
      for(int a:I)items[a].output=M.test(items[a].a,items[a].input);
   }
   ofstream out(dest,ios::binary);assert(out);
   for(auto&u:items){
      assert(!(u.output&~u.input));
      out.put(char(u.output&255));out.put(char(u.output>>8));
   }
   out.close();assert(out);
}
}
#ifndef OCTMULTIMATCHGRAM_INCLUDE
int main(int n,char**argv){
   assert(n==5);
   matchgram120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
