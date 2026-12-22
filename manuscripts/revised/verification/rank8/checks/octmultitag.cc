// Proper common supports at valuation seven. C++17 with assertions.
// Read the split projections, followed by the two binary streams of
// octmulticlip. Write a signed stream, the updated flags, and the
// allowed shapes as two bytes per lift, low byte first.
#include "verification.hpp"
#include <memory>
#define OCTMULTIDUAL_INCLUDE
#include "octmultidual.cc"
namespace tag120 {
using namespace dual120;
using dual120::Match;
using dual120::Group;
using dual120::Record;
using dual120::Shape;
using dual120::Profile;
using dual120::Lists;

struct Join:Match {
   using Match::Match;
   const Group& entries(int t,int q){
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
         if(!six120::C.good(z,n,false))return false;
         auto y=record(z,i,j,a,n,false);
         auto p=second120::profile(z,n,false);assert(p);
         int k=signature(z,n)+8*int(leading2(p->first,p->second))+16*((p->first>>1)&1);
         for(int d=1;d<q;d+=2)it->second[y.scale(d,q)].insert(k);
         return false;
      });
      return it->second;
   }
   using Answers=set<array<int,3>>;
   map<Shape,Answers> res;
   const Answers& solve_all(const Shape&t){
      auto[it,fresh]=res.try_emplace(t);
      auto&out=it->second;if(!fresh)return out;
      if(t.size()==3){
         assert(t[0]==6&&t[1]==6&&t[2]%32==6);
         const auto&X=entries(6,64);const auto&Y=entries(t[2],64);
         for(auto&u:targets)for(auto&[a,A]:X)for(auto&[b,B]:X){
            auto z=Y.find(u.subtract(a,64).subtract(b,64));
            if(z==Y.end())continue;
            for(int s:A)for(int v:B)for(int w:z->second)if(((s|v|w)&8)&&s<=v)
               out.insert({s,v,w});
         }
      }else{
         assert(t.size()==2);
         int q=t[0]%32&&t[1]%32?64:32;
         const auto&X=entries(t[0],q);const auto&Y=entries(t[1],q);
         for(auto&u:targets)for(auto&[a,A]:X){
            auto z=Y.find(u.subtract(a,q));if(z==Y.end())continue;
            for(int s:A)for(int v:z->second)if((s|v)&8)
               out.insert({s,v,-1});
         }
      }
      return out;
   }
};
vector<Shape> shapes(int h){
   if(h==5)return {};
   assert(h==9||h==3);
   int s=h==9?224:192;
   return {{6,6,s+6},{70,s+6},{h==9?166:134,s+6},
           {s+4,s+4},{s+4,s+8},{s+4,s+12},{s+6,s+6},
           {s+8,s+8},{s+8,s+12},{s+12,s+12}};
}
int position(int h,const Shape&t){
   auto S=shapes(h);
   auto it=find(S.begin(),S.end(),t);assert(it!=S.end());
   return int(it-S.begin());
}

struct Reader {
   const char* file; const char* flags;
   template<class Fn>void scan(Fn fn){
      ifstream f(file,ios::binary),g(flags,ios::binary);
      assert(f&&g);
      Signed a;int n=0;
      while(a.read(f)){
         int k=g.get();assert(k>=0&&k<=3);
         fn(a,k);n++;
      }
      assert(n==2050407&&f.eof()&&g.get()<0&&g.eof());
   }
};
using Locals=map<Profile,set<Shape>>;
Locals groups(const Lists&l){
   Locals out;
   for(auto&[p,r]:l.tests)out[p]=local(l,p);
   return out;
}
void run(const char*src,const char*in,const char*flags,
         const char*dest,const char*out,const char*file){
   low120::init();second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto O=basefour::orders(5,0);auto L=catalog(src);
   Reader reader{in,flags};
   map<int,map<F,int>> seen;
   reader.scan([&](const Signed&a,int k){
       if(k&1)seen[a.pos].try_emplace(column(L.at(a.pos-1),a));
   });
   map<pair<Basis,int>,int> index;
   vector<unique_ptr<Join>> by;
   map<int,set<Shape>> used;
   for(auto&[pos,X]:seen){
       auto&r=L.at(pos-1);int h=pairmask(r);
       auto[it,new_key]=index.try_emplace(make_pair(r.E,h),index.size());
       if(new_key)by.push_back(make_unique<Join>(r.E,h));
       auto&J=*by[it->second];
       set<F> points;for(auto&[x,t]:X)points.insert(x);
       Lists l(h,r,O.at(r.id),points,false);
       map<Profile,int> bits;
       for(auto&[p,q]:groups(l))for(auto&s:q)if(!J.solve_all(s).empty()){
           bits[p]|=1<<position(h,s);
           used[h].insert(s);
       }
       for(auto&[x,t]:X)t=bits[Profile(r,l.i,l.j,x)];
   }
   for(int h:{3,5,9})cout<<"Shapes "<<h<<" "<<used[h].size()<<endl;
   cout<<"Joined "<<seen.size()<<" "<<by.size()<<endl;
   ofstream f(dest,ios::binary),g(out,ios::binary),d(file,ios::binary);
   map<int,array<int,4>> counts;
   map<int,array<int,10>> table;
   int left=0;set<int>I,P;set<Basis>E;
   reader.scan([&](const Signed&a,int k){
      auto&r=L.at(a.pos-1);int mask=0;
      if(k&1){
         mask=seen.at(a.pos).at(column(r,a));
         auto&b=counts[pairmask(r)];
         ++b[0];if(!mask)k--;
         if(!k)return;
         ++b[k];
         for(int u=0;u<10;u++)if(mask>>u&1)table[pairmask(r)][u]++;
      }
      a.write(f);g.put(char(k));d.put(char(mask&255));d.put(char(mask>>8));
      I.insert(r.id);P.insert(a.pos);E.insert(r.E);left++;
   });
   f.close();g.close();d.close();assert(f&&g&&d);
   for(auto&[h,c]:counts){
      cout<<"Tags "<<h;for(int x:c)cout<<" "<<x;cout<<endl;
   }
   for(auto&[h,a]:table){
      cout<<"Table "<<h;for(int x:a)cout<<" "<<x;cout<<endl;
   }
   cout<<"Left "<<P.size()<<" "<<I.size()<<" "<<E.size()<<" "<<left<<endl;
}
}
#ifndef OCTMULTITAG_INCLUDE
int main(int argc,char**argv){
    assert(argc==7);
    tag120::run(argv[1],argv[2],argv[3],argv[4],argv[5],argv[6]);
}
#endif
