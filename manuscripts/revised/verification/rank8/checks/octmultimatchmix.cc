// Conductor 120 at valuation seven, matched supports only.
// Arguments: catalog, signed records, shape masks, signature table,
// output. The output records one four-byte mask per signed record.
#define OCTMULTIMATCHGRAM_INCLUDE
#include "octmultimatchgram.cc"
namespace matchgram120{
using A3=array<int,3>;
using dual120::Record;
using Iset=map<A3,int>;
using U64=uint64_t;
static bool operator<(const Local&a,const Local&b){
   return tie(a.t,a.x)<tie(b.t,b.x);
}
struct Bank{
   vector<LowRecord>L;
   vector<Basis>O;
   map<pair<Basis,int>,map<int,map<F,int>>>M;
   map<pair<int,int>,Iset>Q;
   map<int,vector<int>>indices;
   struct Item{Signed a;int t;unsigned result=0;};
   vector<Item>items;
   Bank(const char*prefix,const char*signs,const char*masks,const char*answers){
      low120::init();
      second120::normalizer=prod(global120::generators[4],global120::generators[4]);
      L=catalog(prefix);
      O=basefour::orders(5,0);
      ifstream f(signs,ios::binary),d(masks,ios::binary);
      assert(f&&d);
      Signed a;
      while(a.read(f)){
         int b=d.get(),c=d.get();assert(b>=0&&c>=0);
         int t=b+256*c;assert(t&&t<1024);
         int p=a.pos-1;
         auto&r=L.at(p);
         indices[p].push_back(int(items.size()));
         items.push_back({a,t});
         M[{r.E,pairmask(r)}][p][column(r,a)]|=t;
      }
      assert(f.eof()&&d.get()<0&&d.eof()&&items.size()==225684);
      ifstream in(answers);assert(in);
      for(string row;getline(in,row);){
         int p,k,b;A3 a;
         istringstream s(row);assert(s>>p>>k);
         while(s>>a[0]>>a[1]>>a[2]>>b)Q[{p-1,k}][a]=b;
         assert(s.eof());
      }
      assert(in.eof());
   }
   void save(const char*dest)const{
      ofstream out(dest,ios::binary);assert(out);
      for(auto&i:items)for(int b=0;b<32;b+=8)out.put(char((i.result>>b)&255));
      out.close();assert(out);
   }
};

// Quotients R_k from the global column, with their mod-four values.
// A Low stores R_1,...,R_7 and a separate slot 0 for the mixed ratio.
using Low=array<unsigned short,8>;
unsigned short pack4(const F&y){
   unsigned x=0;for(int i:y)x=x*4+(i&3);return x;
}
static bool okr(F z,int i,int j,int n,Low&r){
   F iz=power(z,95,16);
   for(int k=1;k<8;k++){
      F f=times2(power(residue(half(prod(act(k,rho),invrho)),4),n,4),times2(iz,residue(act(k,z),4),4),4);
      for(int g=0;g<8;g++)if(sign(i^j,g)>0&&residue(act(g,f)-f,4)!=F{})return false;
      r[k]=pack4(f);
   }
   return true;
}
static U lambda(const Mat&c,int n,int g,int k){
   Z t=four120::Pair::shrink(c[g],n).inv()*four120::Pair::shrink(c[g^k],n);
   return ((t.a&3)<<6)+((t.b&3)<<4)+((t.c&3)<<2)+(t.d&3);
}
struct Global{
   struct Entry {
      int code;F z; Low r;
   };
   struct Bucket {
      map<Record,int> r;
      vector<Record> keys;
      vector<vector<Entry>> list;
      int n=0;
      int add(const Record&v){
         auto[it,b]=r.try_emplace(v,keys.size());
         if(b){keys.push_back(v);list.emplace_back();}
         return it->second;
      }
   };
   map<int,Bucket> db;
   int h,i,j;
   Basis W;
   map<A4,int> ids;
   Global(const Basis &E,int h):h(h),W(doubled(E)){tie(i,j)=labels(h);}
   Bucket& get(int t){
      auto[it,b]=db.try_emplace(t);
      if(!b)return it->second;
      auto&X=it->second;
      bool vac=t==256;int a=t>>5,n=t%32;
      auto push=[&](F z){
         if(!six120::C.good(z,n,vac))return false;
         auto p=second120::profile(z,n,vac);assert(p);
         int k=vac?0:signature(z,n)+8*int(leading2(p->first,p->second))+16*((p->first>>1)&1);
         z=normal(residue(z,16),16);auto v=record(z,i,j,a,n,vac);
         Low w{};if(!vac&&!okr(z,i,j,n,w))return false;
         for(int d=1;d<(vac?2:16);d+=2){
            int m=X.add(v.scale(d,64));X.list[m].push_back({k,residue(d*z,16),w});++X.n;
         }
         return false;
      };
      if(vac)induction(W).each(push);
      else {
         auto R=kernel(W,mirror120::mask(i,j,a));
         for(int l=0;l<n;l++)cut(R);
         Slice(R,n).each(push);
      }
      return X;
   }
   int want(int r,int a,int k,int b){
      auto[it,fresh]=ids.try_emplace(A4{r,a,k,b},-1);
      if(fresh){
         auto&u=db.at(256).keys[r];auto w=u.subtract(db.at(a).keys[k],64);
         auto&v=db[b].r;auto y=v.find(w);if(y!=v.end())it->second=y->second;
      }
      return it->second;
   }
};
// Divide out the same power of two and of 1-zeta as in shrink.
struct Ratios{
 F v;
 Ratios(int n,const Mat&c,int g){
    Z z=four120::Pair::shrink(c[g],n).inv();
    F inv=residue(four120::Space::cv(z),16);
    static auto fac=[](){
       array<array<F,8>,13> u{};
       auto r=four120::Space::cv(Z{1,1,1,1});
       for(int h=0;h<8;h++){
           auto s=residue(half(prod(r,act(h,rho))),16);
           auto t=residue(half(power(residue(act(h,rho),32),4,32)),16);
           for(int n:{0,4,6,8,12})
              u[n][h]=times2(power(t,n/4,16),power(s,n%4,16),16);
       }
       return u;
    }();
    v=times2(fac.at(n)[g],inv,16);
 }
};
U64 pack8(const F&a,int f=1){
 U64 k=0;for(int i=0;i<8;i++)k|=U64((a[i]*f)&31)<<(8*i);return k;
}
// Two packed arrays of eight coefficients, respectively modulo
// 16 (doubled) and 32. Each value occupies a separate byte.
struct FC{
 U64 x=0,y=0;
 FC()=default;
 FC(U64 x,U64 y):x(x),y(y){}
 explicit FC(const F&z):x(pack8(z,2)),y(pack8(times2(z,z,32))){}
 FC operator+(const FC&b)const{return {sum(x,b.x),sum(y,b.y)};}
 FC operator-(const FC&b)const{return {sub(x,b.x),sub(y,b.y)};}
 FC scale(int t)const{return {mulh(x,t),mulh(y,t)};}
 bool operator<(const FC&b)const{return tie(x,y)<tie(b.x,b.y);}
};
struct Pair{
    int r;FC z;Low q;
    bool operator<(const Pair&y)const{return tie(r,q,z)<tie(y.r,y.q,y.z);}
};
struct Codes{
   int t;
   U64 lambda=0;
   set<int> ids;
   map<Pair,set<int>> data;
   void trim(){
      for(auto&[k,x]:data)ids.insert(x.begin(),x.end());
   }
};
struct Mix{
   Global G;
   map<Local,Codes> block;
   map<pair<Local,Local>,Codes> pairs;
   Mix(const Basis&E,int h):G(E,h){}
   Codes&get(Local a){
      auto[it,b]=block.try_emplace(a);
      if(!b)return it->second;
      auto&out=it->second;out.t=a.t;
      bool vac=a.t==256;int h=a.t>>5,n=a.t%32;
      auto c=local_row(a.x);auto&X=G.get(a.t);
      vector<pair<int,Ratios>> reps;
      for(int g=0;g<8;g++)if(sign(G.i^G.j,g)>0){
          if(h>0&&h<8&&g>=(g^h))continue;
          if(!h&&g)continue;
          if(!vac){
              U64 r=0;for(int k=0;k<8;k++)r=256*r+matchgram120::lambda(c,n,g,k);
              if(g&&r!=out.lambda)return out;
              out.lambda=r;
          }
          reps.emplace_back(g,Ratios(n,c,g));
      }
      for(int r=0;r<int(X.list.size());r++)for(auto&d:X.list[r]){
          Low q=d.r;
          FC sum,first;
          bool ok=true;
          for(auto&[g,T]:reps){
             F y=times2(act(g,d.z),T.v,16);
             if(!g){
                first=FC(y);
                q[0]=pack4(y)&(vac?0x5555:0xffff);
             }else if(!vac&&pack4(y)!=q[0])ok=false;
             sum=sum+FC(y);
          }
          if(ok)out.data[{r,vac?first.scale(8)-sum:sum,q}].insert(d.code);
      }
      out.trim();
      return out;
   }
   Codes&get(const Rows&l,const Part&a){
      auto x=l.rows.at(a.a);
      auto&X=get(x);if(a.b<0)return X;
      auto y=l.rows.at(a.b);auto&Y=get(y);
      auto[it,fresh]=pairs.try_emplace(make_pair(x,y));if(!fresh)return it->second;
      Codes&C=it->second;C.t=7;if(X.lambda!=Y.lambda)return C;C.lambda=X.lambda;
      auto&D=G.db[7];auto&E=G.db.at(6);
      for(auto&[u,A]:X.data)for(auto&[v,B]:Y.data)if(u.q==v.q){
         int k=D.add(E.keys[u.r].subtract(Record{}.subtract(E.keys[v.r],64),64));
         auto&z=C.data[{k,u.z+v.z,u.q}];
         for(int a:A)for(int b:B)z.insert(32*a+b);
      }
      C.trim();return C;
   }
};
}
namespace matchgram120{
using A6=array<int,6>;
// Codes are sorted within interchangeable types. Each bit records
// companion, shape, two or three signatures and the repetition flag.
struct Signatures {
 vector<A6> list;
 map<pair<int,int>,unsigned> required;
 static A6 label(int h,int k,A3 a,int b){
    if(!k&&a[0]>a[1])swap(a[0],a[1]);
    if(k>=3&&a[0]>a[1])swap(a[0],a[1]);
    return {h,k,a[0],a[1],a[2],b};
 }
 Signatures(Bank&db){
    set<A6> all;
    for(auto&[ix,D]:db.M){
       auto h=ix.second;
       for(auto&[p,X]:D){
          int v=0;for(auto&[x,q]:X)v|=q;
          for(int k=0;k<10;k++)if(v>>k&1)
             for(auto&[a,m]:db.Q.at({p,k}))for(int b=0;b<=m;b++)
               all.insert(label(h,k,a,b));
       }
    }
    list.assign(all.begin(),all.end());assert(list.size()<=32);
    for(auto&[a,x]:db.Q){
       auto [p,k]=a;int h=pairmask(db.L[p]);
       for(auto&[u,m]:x)for(int b=0;b<=m;b++)required[a]|=bit(label(h,k,u,b));
    }
 }
 unsigned bit(A6 a)const{
    auto t=lower_bound(list.begin(),list.end(),a);
    return t==list.end()||*t!=a?0:1u<<(t-list.begin());
 }
 unsigned bits(int h,int k,int a,int b,bool rep)const{
    A3 x{a,b,-1};if(!k)x={a/32,a%32,b};
    return bit(label(h,k,x,rep));
 }
};
struct Join{
   const Signatures&S;
   Mix K;
   using Key=tuple<const Codes*,const Codes*,const Codes*>;
   map<Key,unsigned> found;
   Join(const Signatures&S,const Basis&E,int h):S(S),K(E,h){}
   unsigned test(const Codes&X,const Codes&Y,const Codes&T,int k){
      if(X.lambda!=Y.lambda)return 0;
      if(X.t>Y.t)return test(Y,X,T,k);
      auto[it,fresh]=found.try_emplace(make_tuple(&X,&Y,&T));
      if(!fresh)return it->second;
      unsigned&ans=it->second;
      unsigned possible=0;
      for(int x:X.ids)for(int y:Y.ids){
         possible|=S.bits(K.G.h,k,x,y,false);
         if(&X==&Y&&x==y)possible|=S.bits(K.G.h,k,x,y,true);
      }
      if(!possible)return 0;
      // Each key records a radical and ratio record, an ordered
      // mod-four profile and the two sums in the mixed ratio.
      for(auto&u:T.data)for(auto&v:X.data){
         const auto&a=v.first;
         if((a.q[0]&0x5555)!=u.first.q[0])continue;
         int r=K.G.want(u.first.r,X.t,a.r,Y.t);
         if(r<0)continue;
         auto p=Y.data.find({r,u.first.z-a.z,a.q});
         if(p==Y.data.end())continue;
         for(int x:v.second)for(int y:p->second){
            ans|=S.bits(K.G.h,k,x,y,false);
            if(&X==&Y && &a==&p->first && x==y)
               ans|=S.bits(K.G.h,k,x,y,true);
         }
         if(ans==possible)return ans;
      }
      return ans;
   }
};

// Reproduce the row test of octmultimatchgram with an
// additional callback on each compatible pair of x rows.
template<class Fn>
static bool scan(Match&M,const Signed&a,int tags,Fn collect){
   M.buckets.clear();M.good.clear();
   const Rows&L=M.L;
   const auto&r=M.r;
   static const Pattern pattern;
   Profile p(r,L.i,L.j,column(r,a));
   Gram g(r,a);
   auto [key,d]=Hasher::wanted(r,a,L.j);
   int target=-4*a.xy[L.v+6];
   bool done=false;
   L.each(p,tags,[&](int k,const Part&b,const Part&c,const array<Value,4>&){
      auto&X=M.bucket(b,g);if(X.empty())return false;
      auto&Y=M.bucket(c,g);if(Y.empty())return false;
      for(auto&[e,A]:X){
         auto it=Y.find({target-e.z,sub(key,e.sig)});
         if(it==Y.end())continue;
         for(auto&v:A){
            auto q=g;if(!v.sub(q))continue;
            for(auto&z:it->second){
               auto t=q;if(!z.sub(t))continue;
               if(!pattern.test(k,v,z,d))continue;
               return done=collect(k,b,c);
            }
         }
      }
      return false;
   });
   return done;
}
void mixed(const char*prefix,const char*signs,const char*masks,
            const char*answers,const char*dest){
   Bank db(prefix,signs,masks,answers);
   Signatures S(db);
   for(auto&a:S.list){
      cout<<"tag";for(int z:a)cout<<" "<<z;
      cout<<endl;
   }
   for(auto&[ix,D]:db.M){
      Join K(S,ix.first,ix.second);
      for(auto&[p,X]:D){
         auto&r=db.L.at(p);
         auto&O=db.O.at(r.id);
         Rows L(ix.second,r,O,X);
         Match M(r,L,O);
         unsigned all[10]{};
         for(int k=0;k<10;k++)all[k]=S.required[{p,k}];
         for(int ii:db.indices.at(p)){
            auto&item=db.items.at(ii);
            auto&u=K.K.get({256,column(r,item.a)});
            unsigned target=0;
            for(int k=0;k<10;k++)if(item.t>>k&1){
               assert(all[k]);target|=all[k];
            }
            unsigned&out=item.result;
            scan(M,item.a,item.t,[&](int k,const Part&b,const Part&c){
               if(all[k]&~out){
                  auto&x=K.K.get(L,b);
                  auto&y=K.K.get(L,c);
                  out|=K.test(x,y,u,k)&all[k];
               }
               return out==target;
            });
         }
      }
   }
   db.save(dest);
}
}
#ifndef OCTMULTIMATCHMIX_INCLUDE
int main(int n,char**argv){
   assert(n==6);
   matchgram120::mixed(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
