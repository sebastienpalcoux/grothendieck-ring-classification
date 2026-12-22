// Smaller groups at valuation seven, local and global characters.
// Input the projection file of octmultisplit and the two binary files
// of octmultimirrorbound. The fourth file receives one byte per lift.
#ifndef OCTMULTIMIRROR_INCLUDE
#define OCTMULTIMIRROR_INCLUDE
#include "octmultimirror.cc"
#endif
namespace dual120{
using namespace mirror120;
using mirror120::Key;
using mirror120::Part;
using mirror120::Profile;
using mirror120::Lists;
using mirror120::Weight;
using mirror120::Value;
using Shape=vector<int>;  // 32h+n per group

// In the list of half supports two groups of two are recorded as a
// sum of x and a sum of x^2 at each of i,j. Recover both assignments.
Shape tags(const Part&a,int i,int j){
   if(a.h>=0)return {32*a.h+a.n};
   int u=indexof(i),v=indexof(j);
   for(int l=0;l<7;l++)if(l!=u&&l!=v)assert(!a.x[l]);
   auto entries=[](int s,int w){
      int d=2*w-s*s;assert(d>=0);
      int r=isqrt(d);assert(r*r==d&&!(r+s&1));
      return pair<int,int>{(s+r)/2,(s-r)/2};
   };
   auto [b,c]=entries(a.key.x,a.x[u]);
   auto [d,e]=entries(a.key.y,a.x[v]);
   bool found=false;
   for(int x:{b,c})for(int y:{d,e}){
      F w{};w[u]=x;w[v]=y;
      // Only the first two active coefficients can occur.
      bool integral=true;
      for(auto&r:D0){
          int s=inner_product(w.begin(),w.end(),r.begin(),0);
          if(s%8)integral=false;
      }
      if(!integral)continue;
      Mat z=local_row(w);
      int n=four120::PS::sval(z[0]);
      if(n!=four120::PS::sval(z[4])||n>=20)continue;
      assert(n==6);found=true;
   }
   assert(found);return {6,6};
}
set<Shape> local(const Lists&l,const Profile&p){
   static const Weight W;
   set<Shape> out;
   for(auto&[m,A]:l.half){
      Key n=p.t.minus(m);if(n<m)continue;
      auto b=l.half.find(n);if(b==l.half.end())continue;
      for(auto&x:A)if(p.ok(x.x))for(auto&y:b->second)if(p.ok(x.x+y.x)){
         if(!W.good(p,{x.block.row[0],x.block.row[1],
                       y.block.row[0],y.block.row[1]}))continue;
         auto a=tags(x,l.i,l.j),d=tags(y,l.i,l.j);
         a.insert(a.end(),d.begin(),d.end());sort(a.begin(),a.end());
         out.insert(a);
      }
   }
   assert(!out.empty());return out;
}

// For a group record its contributions to both J sums and to all
// 35 moments. Store the latter modulo 32, doubling the nonsquares.
struct Record {
   int x=0,y=0;
   array<unsigned char,280> m{};
   bool operator<(const Record&b)const{return tie(m,x,y)<tie(b.m,b.x,b.y);}
   Record subtract(const Record&b,int q)const{
      Record w;
      w.x=rem2(x-b.x,q);w.y=rem2(y-b.y,q);
      for(int l=0;l<280;l++)w.m[l]=(m[l]+32-b.m[l])&31;
      return w;
   }
   Record scale(int a,int q)const{
      Record w=*this;w.x=x*a%q;w.y=y*a%q;return w;
   }
};
Record record(F z,int i,int j,int h,int n,bool vac){
   constexpr int at[]={0,2,4,6,1,3,5,7};
   z=residue(z,16);
   F u=radical(times2(z,power(rho,n,64),64));
   int s=size(h)/2;
   Record out;out.x=rem2(s*u[at[i]],64);out.y=rem2(s*u[at[j]],64);
   F iz=power(z,95,16);assert(times2(z,iz,16)==::one);
   F f[8];
   for(int k=0;k<8;k++){
      F r=power(residue(half(prod(act(k,rho),invrho)),16),n,16);
      f[k]=times2(r,times2(iz,residue(act(k,z),16),16),16);
   }
   int ix=0;
   for(int a=1;a<8;a++)for(int b=0;b<=a;b++){
       auto w=times2(f[a],f[b],32);
       F r{};
       for(int g=0;g<8;g++)if(sign(i^j,g)>0){
           if(h>0&&h<8&&g>=(g^h))continue;
           if(!h&&g)continue;
           r=r+act(g,w);
       }
       if(vac)r=8*w-r;
       for(int y:r)out.m[ix++]=rem2((a==b?1:2)*y,32);
   }
   assert(ix==280);return out;
}

int signature(F z,int n){
   auto p=second120::profile(z,n,false);assert(p);
   int g=six120::C.masks[p->first].sig;
   if(n&1)g^=six120::C.sigpi;
   if(g&1)g^=255;
   for(int k=1;k<8;k++){
      int m=0;for(int a=1;a<8;a++)if(sign(a,k)<0)m|=1<<a;
      if(g==m)return k;
   }
   return 0;
}
using Group=map<Record,set<int>>;
struct Match {
   int i,j,h;
   Basis W;
   set<Record> targets;
   map<pair<int,int>,Group> groups;
   map<Shape,int> saved;
   Match(const Basis&E,int h):h(h),W(doubled(E)){
      tie(i,j)=labels(h);
      induction(W).each([&](F z){
          if(six120::C.good(z,0,true))targets.insert(record(z,i,j,8,0,true));
          return false;
      });
   }
   const Group& group(int t,int q){
      auto[it,b]=groups.try_emplace(make_pair(t,q));
      if(!b)return it->second;
      int a=t>>5,n=t%32;
      for(auto v:basis){
         auto f=radical(times2(v,power(rho,n,64),64));
         for(int l=0;l<8;l++)if(eta[l]==i||eta[l]==j)
            assert(!(16*(size(a)/2)*f[l]%q));
      }
      auto R=kernel(W,mirror120::mask(i,j,a));
      for(int l=0;l<n;l++)cut(R);
      Slice(R,n).each([&](F z){
         if(six120::C.good(z,n,false)){
            auto y=record(z,i,j,a,n,false);
            int k=signature(z,n);
            for(int d=1;d<q;d+=2)it->second[y.scale(d,q)].insert(k);
         }
         return false;
      });
      return it->second;
   }
   // 1,2,4 for two copies of the first signature, two of the
   // second, or one of each. At (2,6) only 6 occurs, coded by 1.
   int solve(const Shape&t){
      auto[it,b]=saved.try_emplace(t,0);
      if(!b)return it->second;
      int&r=it->second;
      if(h==5){
         assert(t==Shape({6,6,102}));
         auto&X=group(6,64);auto&Y=group(102,64);
         for(auto&v:targets)for(auto&[a,A]:X)for(auto&[b,B]:X){
            auto z=Y.find(v.subtract(a,64).subtract(b,64));
            if(z==Y.end())continue;
            for(auto s:{&A,&B,&z->second})assert(*s==set<int>{6});
            r=1;
         }
         return r;
      }
      assert(t.size()==2&&(h==3||h==10));
      if(h==3)assert(t[0]>=192&&t[1]<=204&&t[0]<=196&&
                     t[1]-t[0]<=8&&!(t[0]%4||t[1]%4));
      if(h==10)assert(t[0]==36&&(t[1]==36||t[1]==40||t[1]==44));
      int q=t[0]%32?64:32;
      auto&X=group(t[0],q);auto&Y=group(t[1],q);
      for(auto&v:targets)for(auto&[a,A]:X){
          auto z=Y.find(v.subtract(a,q));if(z==Y.end())continue;
          for(int l:A)for(int m:z->second){
             assert(l&&m);
             if((l==i&&m==j)||(l==j&&m==i))continue;
             int k=h==3?4:1;
             assert((l==k||l==5)&&(m==k||m==5));
             r|=l==m?(l==k?1:2):4;
          }
      }
      return r;
   }
};
}
namespace dual120 {
void run(const char*catalog_file,const char*signed_file,
         const char*support_file,const char*out){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto O=basefour::orders(5,0);
   auto L=catalog(catalog_file);
   map<int,set<F>> seen;
   auto read=[&](auto fn){
      ifstream src(signed_file,ios::binary),flags(support_file,ios::binary);
      assert(src&&flags);
      Signed a;
      int total=0;
      while(a.read(src)){
         int f=flags.get();assert(f>=0);
         fn(a,f);
         ++total;
      }
      assert(src.eof()&&total==2920823&&flags.get()<0&&flags.eof());
   };
   read([&](const Signed&a,int f){
      if(f&1)seen[a.pos].insert(column(L.at(a.pos-1),a));
   });
   map<pair<Basis,int>,Match> M;
   map<int,map<F,int>> masks;
   map<pair<int,Shape>,int> forms;
   for(auto&[pos,X]:seen){
      auto&r=L.at(pos-1);
      int h=pairmask(r);
      auto&m=M.try_emplace(make_pair(r.E,h),r.E,h).first->second;
      Lists l(h,r,O.at(r.id),X);
      map<Profile,int> by;
      for(auto&[p,k]:l.tests)for(auto&t:local(l,p))by[p]|=m.solve(t);
      for(auto&x:X){
         int mask=by.at(Profile(r,l.i,l.j,x));assert(mask);
         masks[pos][x]=mask;
      }
   }
   for(auto&[a,m]:M)for(auto&[t,r]:m.saved)forms[{m.h,t}]++;
   cout<<"Dual "<<seen.size()<<" "<<M.size()<<endl;
   for(auto&[k,n]:forms){
      cout<<"Shapes "<<k.first;
      for(int t:k.second)cout<<" "<<t;
      cout<<" : "<<n<<endl;
   }
   ofstream dst(out,ios::binary);assert(dst);
   map<int,array<int,8>> cnt;
   read([&](const Signed&a,int f){
      int r=0;
      if(f&1){
         auto&x=L.at(a.pos-1);
         r=masks.at(a.pos).at(column(x,a));
         cnt[pairmask(x)][r]++;
      }
      dst.put(char(r));
   });
   dst.close();assert(dst);
   for(auto&[h,m]:cnt){
      cout<<"Choices "<<h;
      for(int k=1;k<=7;k++)cout<<" "<<m[k];cout<<endl;
   }
}
}
#ifndef OCTMULTIDUAL_INCLUDE
int main(int argc,char**argv){
   assert(argc==5);
   dual120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
