// Common supports with two active primitive modes at valuation seven.
// C++17, assertions enabled. Use the two records of octmultisplit.
// The output has the same signed format, with a separate byte of flags.
#define OCTMULTISPLIT_INCLUDE
#include "octmultisplit.cc"

namespace mirror120 {
using namespace section120;
using lift120::Signed;
using fork120::mode;
using low120::LowRecord;
using four120::Z;
using four120::Mat;

vector<LowRecord> catalog(const char* path){
   ifstream f(path);vector<LowRecord> L;LowRecord r;
   while(r.read(f))L.push_back(r);
   assert(f.eof()&&L.size()==15159);return L;
}
F column(const LowRecord&r,const Signed&p){
   F x{};
   for(int i=0;i<6;i++)x[i]=p.xy[i];
   assert(!(r.p[8]%2048));x[6]=r.p[8]/2048;x[7]=32;
   return x;
}
int pairmask(const LowRecord&r){
   if(r.p[0]||r.p[1]||r.p[2]||r.p[7])return 0;
   int h=0;
   for(int j=0;j<4;j++)if(r.p[j+3]){
      if(r.p[j+3]!=D/2)return 0;
      h|=1<<j;
   }
   if(h==3||h==5||h==9||h==10){
      assert(!r.p[0]&&!r.p[1]&&!r.p[2]&&!r.p[7]);return h;
   }
   return 0;
}
pair<int,int> labels(int h){
   int i=-1,j=-1;
   for(int k=0;k<4;k++)if(h>>k&1)(i<0?i:j)=mode[k];
   assert(i>=0&&j>=0);return {i,j};
}
int indexof(int i){
   for(int k=0;k<7;k++)if(label[k]==i)return k;
   assert(false);return -1;
}

// d below has scale four. At the two stated minima, verify the
// character k and the incompatibility in the disjoint case.
struct Tests {
   using Triple=tuple<Basis,int,int>;
   set<Triple> sections;
   map<pair<int,F>,int> table;
   int test(int h,const F& x){
      auto[i,j]=labels(h);
      auto C=local_row(x);Z d[8]{},f[8]{};
      int v=99,w=99;
      for(int g=0;g<8;g++)if(sign(i^j,g)>0){
         Z inv=C[g].inv();
         for(int a=1;a<8;a++){
            auto y=inv*C[g^a];
            if(!g)f[a]=y;
            auto t=f[a]-y;
            v=min(v,four120::PS::sval(t));d[a]=d[a]+t;
         }
      }
      for(int a=1;a<8;a++)w=min(w,four120::PS::sval(d[a]));
      if(v!=10||w!=14)return 0;
      int k=0;
      for(int b:{1,4,5}){
         bool ok=true;
         for(int a=1;a<8;a++)
            ok&=((f[a]-four120::root[0]*sign(b,a))*4+d[a]).div(16);
         if(ok)k=b;
      }
      assert(k);
      int s=0;bool small=false;
      for(int l:{i,j}){
         int a=x[indexof(l)];
         if(a){small|=abs(a)!=16;s^=l^k;}
      }
      bool same=true;
      for(int a=1;a<8;a++)
         same&=d[a].div(16)==(sign(a,s)==1);
      assert(small||!same);
      return k;
   }
   bool active(int h,const F& x,const Basis&E){
      if(!h)return false;
      auto[it,b]=table.try_emplace(make_pair(h,x));
      if(b)it->second=test(h,x);
      int k=it->second;if(!k)return false;
      auto[i,j]=labels(h);
      for(int l:{i,j})if(sections.emplace(E,l,k).second)
         for(auto z:kernel(doubled(E),(1<<l)|(1<<k)))assert(!res(z));
      return true;
   }
};

// A group has s=2,4,8 labels. For s=4, h generates the image
// of the signed stabilizer. Use h=0 and h=8 for the two other sizes.
int size(int h){return h==8?8:h?4:2;}
int mask(int i,int j,int h){
   if(!h)return (1<<i)|(1<<j);
   if(h==8)return 254;
   int m=0;for(int l=1;l<=7;l++)if(sign(h,i^l)>0)m|=1<<l;
   return m;
}
struct RowSearch:edge120::System {
   int s,si,sj;
   Tri<N> rows{m};
   F x{},bd{};
   RowSearch(const System&B,int i,int j,int h):System(B),s(size(h)),
                  si(indexof(i)),sj(indexof(j)){
      int keep=mask(i,j,h);
      for(int k=0;k<7;k++){
         if(!(keep>>label[k]&1))for(int a=0;a<3;a++)vanish(k+7*a);
         bd[k]=isqrt((k==6?4608:k==si||k==sj?4096:8192)/s);
      }
      Row u{};u[14+si]=1;u[14+sj]=U(-1);T.add(u);
      for(auto v:T.A){
          Row w{};int k=0;
          for(int l=7;l<N;l++)if(l!=14+si)w[k++]=v[l];
          for(int l=0;l<7;l++)w[19-l]=v[l];
          w[20]=v[14+si];rows.add(w);
      }
      rows.reduce();
   }
   template<class Fn>void rec(int k,Fn& fn){
      if(k==7){
         auto u=local_row(x);
         int n=four120::PS::sval(u[0]);
         if(n<20&&n==four120::PS::sval(u[4]))fn(x,u,n);
         return;
      }
      auto&w=rows.A[19-k];U v=U(-64)*w[20];
      for(int j=0;j<k;j++)v-=w[19-j]*U(x[j]);
      v&=m-1;
      int d=w[19-k];if(v%d)return;
      int step=m/d,b=bd[k],y=-b+rem2(int(v/d)+b,step);
      for(x[k]=y;x[k]<=b;x[k]+=step)rec(k+1,fn);
   }
   template<class Fn>void run(Fn fn){if(!(64%int(m/rows.A[20][20])))rec(0,fn);}
};

// Exact 35 local values, four coefficients each packed into separate
// bytes. Each byte is modulo 32, doubled for congruences modulo 16.
constexpr U bits=0x1f1f1f1f;
U pack(Z v){
   return (v.a&31)|((v.b&31)<<8)|((v.c&31)<<16)|((v.d&31)<<24);
}
using Value=array<U,35>;
Value at(const Mat&u,int g){
   Z v[8];auto z=u[g].inv();
   for(int l=0;l<8;l++)v[l]=u[g^l]*z;
   Value p{};int k=0;
   for(int a=1;a<=7;a++)for(int b=0;b<=a;b++)
      p[k++]=pack(v[a]*v[b]*U(a==b?1:2));
   return p;
}
struct Block {
   array<Value,4> row{};
   Value sum{};
   void set(Mat u,int h,int i,int j,int n){
      for(auto&x:u)x=four120::Pair::shrink(x,n);
      int k=0;
      for(int g=0;g<8;g++)if(sign(i^j,g)>0){
         if(h>0&&h<8&&g>=(g^h))continue;
         if(!h&&g)continue;
         row[k++]=at(u,g);
      }
      assert(k==size(h)/2);
      for(auto&v:row)for(int l=0;l<35;l++)sum[l]=(sum[l]+v[l])&bits;
   }
};
struct Key {
   int x,y;Value v;
   auto as()const{return tie(x,y,v);}
   bool operator<(const Key&b)const{return as()<b.as();}
   Key plus(const Key&b)const{
      Key c{x+b.x,y+b.y,{}};
      for(int i=0;i<35;i++)c.v[i]=(v[i]+b.v[i])&bits;
      return c;
   }
   Key minus(const Key&b)const{
      Key c{x-b.x,y-b.y,{}};
      for(int i=0;i<35;i++)c.v[i]=(v[i]+0x20202020u-b.v[i])&bits;
      return c;
   }
};
struct Profile {
   Key t{};Value aim{};F limit{};
   Profile()=default;
   Profile(const LowRecord&r,int i,int j,const F&x){
      Block p;p.set(local_row(x),8,i,j,0);
      t.x=4*x[indexof(i)];t.y=4*x[indexof(j)];
      for(int g=0;g<35;g++){
         // -8 and 8 coincide on the doubled entries.
         t.v[g]=((p.row[0][g]*8&bits)+0x20202020u-p.sum[g])&bits;
         aim[g]=(p.sum[g]+0x80808080u-p.row[0][g]*4)&bits;
      }
      constexpr int k[]={12,13,3,5,4,6};
      for(int l=0;l<6;l++){
         assert(!(r.p[k[l]]%64));
         limit[l]=4*(1024-x[l]*x[l]-r.p[k[l]]/64);
      }
      assert(!(r.p[9]%1024));
      limit[6]=1024+r.p[9]/64+64*x[6]-4*x[6]*x[6];
   }
   auto as()const{return tie(t,aim,limit);}
   bool operator<(const Profile&p)const{return as()<p.as();}
   bool ok(const F&x)const{
      for(int i=0;i<7;i++)if(limit[i]<x[i])return false;
      return true;
   }
};
struct Weight{
   vector<array<int,4>> r;
   Weight(){
      for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)for(int c=-3;c<=3;c++){
         int d=-a-b-c;
         if(a*a+b*b+c*c+d*d<=12)r.push_back({a+4,b+4,c+4,d+4});
      }
   }
   bool good(const Profile&t,const array<Value,4>&w)const{
      for(const auto&u:r){
         bool ok=true;
         for(int g=0;g<35;g++){
            U a=0;
            for(int i=0;i<4;i++)a+=(w[i][g]*U(u[i]))&bits;
            if((a&bits)!=((t.aim[g]+4*t.t.v[g])&bits)){ok=false;break;}
         }
         if(ok)return true;
      }
      return false;
   }
};
struct Part{
    Key key{};
    Block block;
    F x{};
    int h,n;
};
struct Result{
   bool proper=false,regular=false;
};
struct Lists{
   int i,j,u,v;
   map<Profile,Result> tests;
   set<pair<int,int>> keys;
   map<Key,vector<Part>> half,full;
   Lists(int h,const LowRecord&r,const Basis&O,const set<F>&X,bool include_eight=true){
      tie(i,j)=labels(h);u=indexof(i);v=indexof(j);
      F maxx{};
      for(auto&x:X){
          Profile t(r,i,j,x);keys.emplace(t.t.x,t.t.y);
          tests.try_emplace(t);
          for(int l=0;l<7;l++)maxx[l]=max(maxx[l],t.limit[l]);
      }
      System B;B.parity(O,r.E);B.known(r.p);
      vector<Part> small;
      for(int g=0;g<(include_eight?9:8);g++)if(sign(i^j,g)>0){
         RowSearch T(B,i,j,g);
         T.run([&](F x,const Mat&c,int n){
             int s=size(g)/2;
             Part a;a.h=g;a.n=n;
             a.key.x=s*x[u];a.key.y=s*x[v];
             if(g==8&&!keys.count({a.key.x,a.key.y}))return;
             for(int l=0;l<7;l++){
                a.x[l]=s*x[l]*x[l];
                if(a.x[l]>maxx[l])return;
             }
             a.block.set(c,g,i,j,n);a.key.v=a.block.sum;
             if(g==8)full[a.key].push_back(a);
             else if(!g)small.push_back(a);
             else half[a.key].push_back(a);
         });
      }
      for(int a=0;a<int(small.size());a++)for(int b=0;b<=a;b++){
         auto&x=small[a];auto&y=small[b];
         Part z;z.key=x.key.plus(y.key);z.x=x.x+y.x;
         z.block.row[0]=x.block.row[0];z.block.row[1]=y.block.row[0];
         z.h=-1;z.n=0;half[z.key].push_back(z);
      }
   }
   void solve(){
      static Weight W;
      for(auto&[p,k]:tests){
         auto it=full.find(p.t);
         if(it!=full.end())for(auto&a:it->second){
            if(!p.ok(a.x)||!W.good(p,a.block.row))continue;
            assert(a.n==0);k.regular=true;
         }
         for(auto&[m,A]:half){
             Key n=p.t.minus(m);if(n<m)continue;
             auto b=half.find(n);if(b==half.end())continue;
             for(auto&x:A){
                if(!p.ok(x.x))continue;
                for(auto&y:b->second){
                   if(!p.ok(x.x+y.x))continue;
                   if(W.good(p,{x.block.row[0],x.block.row[1],
                                y.block.row[0],y.block.row[1]})){
                      k.proper=true;break;
                   }
                }
                if(k.proper)break;
             }
             if(k.proper)break;
         }
      }
   }
};
}
namespace mirror120 {
// At size eight compare both radical coefficients with those of beta,
// allowing independent normalization of each projective representative.
int signature_mask(const Basis&E,int h){
   auto[i,j]=labels(h);
   auto W=doubled(E);
   constexpr int at[]={0,2,4,6,1,3,5,7};
   set<pair<int,int>> targets;
   induction(W).each([&](F z){
      if(!six120::C.good(z,0,true))return false;
      auto u=radical(residue(z,16));
      for(int a=1;a<16;a+=2)
         targets.emplace(rem2(a*u[at[i]],16),rem2(a*u[at[j]],16));
      return false;
   });
   int ans=0;
   Slice(kernel(W,254),0).each([&](F z){
      if(!six120::C.good(z,0,false))return false;
      z=residue(z,16);auto u=radical(z);
      if(!targets.count({rem2(u[at[i]],16),rem2(u[at[j]],16)}))
         return false;
      auto p=second120::profile(z,0,false);assert(p);
      int g=six120::C.masks[p->first].sig;
      if(g&1)g^=255;
      bool ok=false;
      for(int k:{1,4,5}){
         int m=0;for(int a=1;a<8;a++)if(sign(a,k)<0)m|=1<<a;
         if(g==m)ans|=1<<k,ok=true;
      }
      assert(ok);return false;
   });
   return ans;
}

void run(const char* catalog_file,const char* signed_file,
         const char* out_file,const char* shape_file){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto O=basefour::orders(5,0);
   auto L=catalog(catalog_file);
   Tests T;
   Signed a;
   map<int,set<F>> seen;
   map<int,array<int,7>> count;
   int n=0,keep=0;
   ifstream input(signed_file,ios::binary);assert(input);
   while(a.read(input)){
      n++;auto&r=L.at(a.pos-1);
      int h=pairmask(r);if(!h)continue;
      auto x=column(r,a);
      if(T.active(h,x,r.E))seen[a.pos].insert(x);
   }
   assert(input.eof()&&n==3565603);input.close();
   cout<<"Mirror "<<seen.size()<<" "<<T.sections.size()<<endl;
   map<pair<Basis,int>,int> signatures;
   map<int,map<F,pair<int,int>>> saved;
   for(auto&[pos,X]:seen){
      auto&r=L.at(pos-1);
      int h=pairmask(r);
      Lists work(h,r,O.at(r.id),X);work.solve();
      auto&dest=saved[pos];
      for(auto&x:X){
         auto v=work.tests.at(Profile(r,work.i,work.j,x));
         int f=v.proper;
         if(v.regular){
            auto[it,b]=signatures.try_emplace(make_pair(r.E,h));
            if(b)it->second=signature_mask(r.E,h);
            f|=it->second;
         }
         dest.emplace(x,make_pair(int(v.regular||v.proper),f));
      }
   }
   cout<<"Signature lists "<<signatures.size()<<endl;
   ifstream file(signed_file,ios::binary);
   ofstream dst(out_file,ios::binary),shape(shape_file,ios::binary);
   set<int> projections,orders;set<Basis> lattices;
   int read=0;
   while(a.read(file)){
      read++;
      auto&r=L.at(a.pos-1);
      int h=pairmask(r),flags=0;
      auto it=saved.find(a.pos);
      if(it!=saved.end()){
         auto jt=it->second.find(column(r,a));
         if(jt!=it->second.end()){
            auto&c=count[h];
            c[0]++;if(jt->second.first)c[1]++;
            flags=jt->second.second;if(!flags)continue;
            c[2]++;
            if(flags==1)c[3]++;
            if(flags>1&&!(flags&1))c[4]++;
            if(flags>1&&(flags&1))c[5]++;
            if((flags&~1)&((flags&~1)-1))c[6]++;
         }
      }
      a.write(dst);shape.put(char(flags));keep++;
      projections.insert(a.pos);orders.insert(r.id);lattices.insert(r.E);
   }
   shape.close();dst.close();assert(file.eof()&&read==n&&shape&&dst);
   for(auto&[h,c]:count){
      cout<<"Supports "<<h;for(int t:c)cout<<" "<<t;cout<<endl;
   }
   cout<<"Mirror left "<<projections.size()<<" "<<orders.size()<<" "
       <<lattices.size()<<" "<<keep<<endl;
}
}
#ifndef OCTMULTIMIRROR_INCLUDE
int main(int argc,char**argv){
   assert(argc==5);
   mirror120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
