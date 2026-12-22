// Excluding completed common supports with loss. C++17 with assertions.
// Inputs: catalog, octmultilosstags signed stream, masks, shapes and tags.
#include "verification.hpp"
#include <sstream>
#define OCTMULTILOSSPAIR_INCLUDE
#include "octmultilosspair.cc"
#define OCTMULTIMATCHMIX_INCLUDE
#include "octmultimatchmix.cc"
namespace lossclose120{
using namespace losspair120;
using matchgram120::Codes;
using matchgram120::Mix;
using losspair120::mode;
using losspair120::Bank;
using losspair120::Part;
using mirror120::Profile;
using mirror120::Key;
using mirror120::Value;
using mirror120::bits;
using W=array<Value,4>;
struct FinalJoin{
   Mix K;
   using Key=tuple<const Codes*,const Codes*,const Codes*>;
   map<Key,bool> found;
   explicit FinalJoin(const Basis&E):K(E,9){}
   // We can allow all pairs checked below on both remaining shapes.
   static bool allowed(int x,int y){
       return (x==9&&(y==9||y==20))||(x==20&&y==9)||(x==26&&y==26);
   }
   bool test(const Codes&X,const Codes&Y,const Codes&T){
      assert(X.t+Y.t==456||X.t+Y.t==468);
      if(X.lambda!=Y.lambda)return false;
      auto[it,fresh]=found.try_emplace(make_tuple(&X,&Y,&T));
      if(!fresh)return it->second;
      for(auto&u:T.data)for(auto&v:X.data){
         const auto&a=v.first;
         if((a.q[0]&0x5555)!=u.first.q[0])continue;
         int r=K.G.want(u.first.r,X.t,a.r,Y.t);
         if(r<0)continue;
         auto q=Y.data.find({r,u.first.z-a.z,a.q});
         if(q==Y.data.end())continue;
         for(int x:v.second)for(int y:q->second){
            if(allowed(x,y)){
               it->second=true;return true;
            }
         }
      }
      return false;
   }
};

// The 35 tuples for the local moments store doubled linear entries.
bool local(const W&w){
   for(int i=1;i<=7;i++){
      int j=i*(i+1)/2-1;
      for(int a=1;a<4;a++)if((w[a][j]^w[0][j])&0x07070707u)return false;
   }
   return true;
}
bool divides(const F&x){
   return (x[2]+x[5])%32==0&&(x[2]-x[5])%32==0;
}
int shape(const Part&x,const Part&y,int l){
    auto val=[](const Part&t){return 32*t.h+t.n;};
    int a=val(x),b=val(y);
    if(a>b)swap(a,b);
    int t=l==3?192:224;
    if(a==-32&&b==t+6)return 0;
    if(l==3)return -1;
    if(a==70&&b==t+6)return 1;
    if(a==166&&b==t+6)return 2;
    if(a==t+4&&b==t+4)return 3;
    if(a==t+6&&b==t+6)return 6;
    if(a==t+8&&b==t+12)return 8;
    return -1;
}
int test(FinalJoin&J,const Codes&T,const Part&x,const Part&y,int shape){
   W w{x.block.row[0],x.block.row[1],y.block.row[0],y.block.row[1]};
   if(!local(w))return 1;
   assert(shape==3||shape==8);
   auto c=local_row(x.row)[0],d=local_row(y.row)[0];
   if(shape==3&&(c-d).div(4)&&(!divides(x.row)||!divides(y.row)))return 2;
   auto&X=J.K.get({32*x.h+x.n,x.row});
   auto&Y=J.K.get({32*y.h+y.n,y.row});
   assert(!J.test(X,Y,T));
   return 3;
}
void run(const char*catalogue,const char*input,const char*mask,
         const char*shapes,const char*tags){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(catalogue);auto O=basefour::orders(5,0);
    map<int,map<F,int>> pos;
    map<int,int> from;
    ifstream q(tags);string line;
    while(getline(q,line)){
        istringstream in(line);int p,l,m,k,w;
        assert(in>>p>>l>>m>>k>>w);
        assert(m==0&&l==mode(L.at(p-1))&&k>=0&&k<14);
        from[p]|=1<<k;
        if(k==3||k==8){
            int x,y,z,s;bool any=false;
            while(in>>x>>y>>z>>s){
                assert(z==-1&&FinalJoin::allowed(x,y));any=true;
            }
            assert(any&&in.eof());
        }
    }
    assert(q.eof());
    ifstream f(input,ios::binary),g(mask,ios::binary),b(shapes,ios::binary);
    assert(f&&g&&b);Signed a;int n=0,active=0;
    while(a.read(f)){
        ++n;
        int k=g.get(),lo=b.get(),hi=b.get();assert(lo>=0&&hi>=0);
        int m=lo+256*hi;
        assert((k==0||k==2||k==4||k==6)&&bool(k&2)==bool(m));
        if(m){
            auto&r=L.at(a.pos-1);
            assert((m&from.at(a.pos))==m);
            assert(mode(r)==3 ? m==1 : mode(r)==7&&!(m&~335));
            pos[a.pos][column(r,a)]|=m;++active;
        }
    }
    assert(n==143086&&f.eof()&&g.get()<0&&b.get()<0);
    map<pair<int,int>,array<long,4>> sums;
    map<Basis,FinalJoin> J;
    int done=0;
    for(auto&[p,X]:pos){
       auto&r=L.at(p-1);int l=mode(r);assert(l);
       set<F> choices;for(auto&[x,t]:X)choices.insert(x);
       Bank u(l==3?3:9,r,O.at(r.id),choices,false);
       auto&s=J.try_emplace(r.E,r.E).first->second;
       for(auto&[x,m]:X){
          auto t=u.view(r,x);++done;
          Codes none{};
          const auto&T=l==7?s.K.get({256,x}):none;
          for(auto&[k,A]:u.half){
              auto n=t.t.minus(k);if(n<k)continue;
              auto B=u.half.find(n);if(B==u.half.end())continue;
              for(auto&b:A)if(t.ok(b.x))for(auto&c:B->second)if(t.ok(b.x+c.x)){
                 int z=shape(b,c,l);if(z<0||!(m>>z&1))continue;
                 int v=test(s,T,b,c,z);
                 sums[{l,z}][v]++;
              }
          }
       }
    }
    cout<<"Rows "<<active<<" "<<pos.size()<<" "<<done<<endl;
    for(auto&[k,v]:sums){cout<<k.first<<" "<<k.second;for(auto t:v)cout<<" "<<t;cout<<endl;}
}
}
#ifndef OCTMULTILOSSCLOSE_INCLUDE
int main(int argc,char**argv){
    assert(argc==6);
    lossclose120::run(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
