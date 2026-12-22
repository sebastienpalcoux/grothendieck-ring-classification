// A phase restriction and a coordinate test at valuation seven.
// C++17 with assertions. Arguments: catalog, input, output.
#define OCTMULTISEVENLEAD_INCLUDE
#include "octmultisevenlead.cc"
namespace sevenshift120 {
using namespace sevenlead120;
struct Shift {
   bool all=true;int hits=0;
   explicit Shift(const Basis&E){
      auto R=kernel(doubled(E),254);for(int i=0;i<8;i++)cut(R);
      F v=power(half(power(rho,4,256)),2,8);
      Slice(R,8).each([&](F z){
         z=residue(z,16);
         if(!six120::C.good(z,8,false))return false;
         int k=tagk(z,8);if(k!=2&&k!=6)return false;
         auto h=second120::profile(z,8,false);assert(h);
         if(!edge120::leading2(h->first,h->second))return false;
         auto a=times2(v,z,8);
         for(int g=1;g<8;g++)if(parity6(act(g,a)-sign(g,4)*a)!=F{})return false;
         auto u=a+act(4,a);
         if(residue(u-act(2,u),8)==F{})all=false;
         ++hits;return false;
      });
   }
};
bool shifted(const Traits&t,const vector<Basis>&O,const LowRecord&r,const Signed&a,const Basis&E){
   if(t.b[3]||t.b[5]||t.b[2]!=8)return false;
   if(a.xy[8]||a.xy[10])return false;
   if(t.X[6]!=-10)return false;
   assert(t.b[4]==8||t.b[4]==24);
   int span=1;
   auto add=[&](F x,int h){
      auto y=radical(x);int z=0;
      for(int i:{0,1}){
          int v=y[4+2*i];assert(v%(8<<h)==0);z|=rem2(v/(8<<h),2)<<i;
      }
      int p=span;for(int i=0;i<4;i++)if(p>>i&1)span|=1<<(i^z);
   };
   for(auto x:E)add(x,0);
   for(auto x:O.at(r.id))for(int i=0;i<=5;i++){
      add(x,i);x=times2(x,x,4096);
   }
   assert(span==15);return true;
}

struct Parity {
  // Saturate the coordinate x of R_4 modulo four.
  Basis W;
  vector<F> beta;
  bool constant=true;
  map<pair<int,int>,map<F,int>> data;
  static int bit(F u){
      u=residue(u,4);
      auto d=times2(act(4,u),power(u,23,4),4);
      assert(residue(d,2)==::one);
      int m=d[1]/2;
      for(int g=0;g<8;g++)assert(int(residue(act(g,d),4)[1]/2)==m);
      return m;
  }
  explicit Parity(const Basis&E):W(doubled(E)){
      set<F>S;
      induction(W).each([&](F z){
         if(six120::C.good(residue(z,16),0,true)){
            if(bit(z))constant=false;
            S.insert(residue(z,4));
         }return false;
      });beta.assign(S.begin(),S.end());
  }
  const map<F,int>&get(int n,int mask){
      auto[it,fresh]=data.try_emplace({n,mask});auto&M=it->second;
      if(!fresh)return M;
      auto R=kernel(W,mask);for(int i=0;i<n;i++)cut(R);
      F v=power(half(power(rho,4,256)),n/4,4);assert(n%4==0&&n<=12);
      auto emit=[&](F z){
         z=residue(z,16);auto y=times2(v,z,4);
         for(int h=1;h<8;h++)if(parity6(act(h,y)-sign(h,4)*y)!=F{})return false;
         if(!six120::C.good(z,n,false))return false;
         auto k=rem6(y);
         auto h=second120::profile(z,n,false);assert(h);
         int q=bit(y);M[k]|=1<<q;
         if(edge120::leading2(h->first,h->second))M[k]|=4<<q;
         return false;
      };
      assert(R.size()>1);Slice(R,n).each(emit);return M;
  }
  int flags(const Datum&d,const Traits&t){
      auto&M=get(d.n,d.mask);if(M.empty())return 0;
      auto c=pc6(local_row(d.x)[0],d.n);
      auto u=times2(c,threefinish120::convert(t.C[0].inv()),4);
      int h=0;
      for(auto b:beta){
        auto p=rem6(times2(u,b,4));
        if(M.count(p))h|=M.at(p);
      }
      return h;
  }
};
struct Bits{
   Parity&P;const XList&B;const Traits&t;
   vector<int> bit;
   Bits(Parity&P,const XList&B,const Traits&t):P(P),B(B),t(t),bit(B.rows.size(),-1){}
   bool test(const Path&w){
      if(!P.constant||t.w>3)return true;
      for(int i:w)if(B.rows[i].n>12)return true;
      int y=1;
      for(int j=0;j<int(w.size());j++){
         int i=w[j];auto&d=B.rows[i];
         if(bit[i]<0)bit[i]=P.flags(d,t);
         int u=bit[i]>>(j?0:2);int x=d.s*d.t[2]*d.t[2];
         y=(u&1?y:0)|(u&2?y<<x:0);
      }
      return y&65537;
   }
};
struct Check {
   Restrict R;
   map<pair<int,Basis>,Low> systems;
   map<int,Leading> leading;
   map<int,Uniform> spaces;
   map<int,Shift> shift;
   map<int,Parity> parity;
   map<tuple<int,int,int,F,F>,bool> cache;
   ll n=0,kept=0,raw=0,hit=0,lifts=0,excluded=0,restricted=0;
   map<F,int> remain;
   bool check(const Basis&E,int e,const Traits&t,Low u,bool angle){
       t.tighten(u);
       for(int i=2;i<=5;i++)assert(exact(u,1<<i)>=5);
       for(int i=0;i<8;i++)assert(PS::sval(t.C[i]-t.C[0]*U(sign(4,i)))>=6);
       XList B(t,2);B.generate(u);
       auto&Y=B.rows;
       auto&C=leading.try_emplace(e,E).first->second;
       vector<array<int,2>> m;
       vector<pair<int,int>> candidates;
       int k=0;
       for(auto&d:Y){
           if(!frob(d,t))continue;
           auto h=C.test(d,t);
           if(!h[0])continue;
           assert(d.n%4==0&&d.s*d.t[2]*d.t[2]>=2);
           assert(__builtin_popcount(unsigned(d.mask))>=2);
           if(angle&&h[1]==68&&d.s==8&&d.mask==254&&d.n==8
             &&d.t[2]==1&&d.t[4]==1&&d.x==F({0,0,0,0,0,0,-8})){
               auto&q=shift.try_emplace(e,E).first->second;
               assert(q.all&&q.hits);
               h[1]=0;
               ++restricted;
           }
           if(h[1])candidates.emplace_back(k,h[1]);
           m.push_back({h[0],0});Y[k++]=d;
       }
       Y.resize(k);
       if(candidates.empty())return false;
       Select T(t,B,m);
       Bits Q(parity.try_emplace(e,E).first->second,B,t);
       auto&U=spaces.try_emplace(e,E).first->second;
       optional<Linear<32>> X;
       // Mark one leading group at a time. Every other group can use
       // the unrestricted parity choices, including leading ones.
       for(auto [i,h]:candidates){
           m[i][1]=h;
           bool ok=T.search([&](const Path&a){
               ++raw;
               if(!Q.test(a))return false;
               ++hit;
               if(!X)X.emplace(U,t,B);
               return X->ok(a);
           });
           assert(T.complete);
           if(ok)return true;
           m[i][1]=0;
       }
       return false;
   }
   bool possible(const vector<Basis>&O,const LowRecord&r,const Signed&a){
       F b=mass(r);assert(bmin(b)==3&&b[2]==8);
       F pattern{b[2],b[4],b[3],b[5]};
       sort(pattern.begin(),pattern.begin()+4);
       assert(pattern==F({0,0,8,8})||pattern==F({0,0,8,24})
         ||pattern==F({0,8,8,16})||pattern==F({0,8,16,24}));
       for(int w:{3,4}){
          Traits t(r,a,w);
          int e=R.get(r,a,t.h,w);
          if(e<0)continue;
          auto E=R.E[e];
          auto[it,fresh]=systems.try_emplace(make_pair(r.id,E));
          if(fresh)it->second.parity(O.at(r.id),E);
          auto u=it->second;u.known(r.p);impose(u,b,a);
          int v=exact(u,60);
          if(w==3&&v<5)assert(R.get(r,a,t.h,4)<0);
          bool ang=shifted(t,O,r,a,E);
          auto[p,add]=cache.try_emplace(make_tuple(a.pos,e,2*w+ang,t.X,signs(b,a)),false);
          if(add)p->second=check(E,e,t,u,ang);
          if(p->second)return true;
          if(v>=6)break;
       }
       return false;
   }
   void run(const char*catalogue,const char*source,const char*dest){
       low120::init();
       second120::normalizer=prod(global120::generators[4],global120::generators[4]);
       auto L=catalog(catalogue);auto O=basefour::orders(5,0);
       ifstream f(source,ios::binary);ofstream o(dest,ios::binary);
       assert(f&&o);Signed a;
       while(a.read(f)){
           ++n;
           auto&r=L.at(a.pos-1);auto&p=r.p;
           if(!p[0]&&!p[1]&&!p[2]&&p[3]==16384){
              ++lifts;
              if(!possible(O,r,a)){++excluded;continue;}
              ++remain[F{p[4]/16384,p[5]/16384,p[6]/16384}];
           }
           a.write(o);++kept;
       }
       o.close();assert(o&&f.eof()&&n==14390&&lifts==6316);
       cout<<"Restrictions "<<restricted<<" from "<<shift.size()<<" lattices"<<endl;
       cout<<"Coordinate test "<<raw<<" "<<hit<<endl;
       cout<<"Lifts "<<lifts<<" excluded "<<excluded<<" leaves "<<kept<<endl;
       for(auto&[t,i]:remain)cout<<"Pattern 1 "<<t[0]<<" "<<t[1]<<" "<<t[2]<<" count "<<i<<endl;
   }
};
}
#ifndef OCTMULTISEVENSHIFT_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);
    sevenshift120::Check check;
    check.run(argv[1],argv[2],argv[3]);
    return 0;
}
#endif
