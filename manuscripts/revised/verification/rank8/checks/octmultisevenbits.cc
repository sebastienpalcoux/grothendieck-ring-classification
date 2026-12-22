// Joint coordinate parity on three of the conductor-eight modes.
// C++17 with assertions. Arguments: catalog, input, output.
#define OCTMULTISEVENSHIFT_INCLUDE
#include "octmultisevenshift.cc"
namespace sevenbits120 {
using namespace sevenshift120;

// Unit residues modulo four, allowing arbitrary odd scalar factors.
struct Pu {
  Basis W;
  vector<F> beta;
  map<pair<int,int>,vector<pair<F,int>>> cache;
  Pu(const Basis&E):W(doubled(E)){
      set<F>K;
      induction(W).each([&](F z){
         if(!six120::C.good(residue(z,16),0,true))return false;
         K.insert(residue(z,4));K.insert(residue(3*z,4));return false;
      });
      beta.assign(K.begin(),K.end());
  }
  const vector<pair<F,int>>&get(int n,int m){
       auto [it,fresh]=cache.try_emplace({n,m});auto&M=it->second;
       if(!fresh)return M;
       auto R=kernel(W,m);
       for(int i=0;i<n;i++)cut(R);
       assert(n%4==0&&n<=12&&R.size()>1);
       auto a=power(half(power(rho,4,256)),n/4,4);
       map<F,int> G;
       auto emit=[&](F z){
           z=residue(z,16);
           auto y=times2(z,a,4);
           for(int k=1;k<8;k++)if(parity6(act(k,y)-sign(k,4)*y)!=F{})return false;
           if(!six120::C.good(z,n,false))return false;
           auto p=second120::profile(z,n,false); assert(p);
           int h=1<<tagk(z,n);
           if(edge120::leading2(p->first,p->second))h+=h<<8;
           G[y]|=h;G[residue(3*y,4)]|=h;return false;
       };
       Slice(R,n).each(emit);
       for(auto&u:G)M.push_back(u);
       return M;
  }
};
using QP=uint64_t;
struct Joint {
  using A=array<QP,8>;
  Pu&P;const XList&B;const Traits&t;
  map<A,vector<pair<F,int>>> beta;
  struct Item{
     vector<int> points;
     map<A,vector<pair<F,int>>> V;
  };
  map<int,Item>D;
  // The 64 coordinate bits of R_1,...,R_7 and f.
  QP pos(F z,F c){
      auto u=power(z,23,4);
      assert(times2(z,u,4)==::one&&times2(c,power(c,23,4),4)==::one);
      QP x=0;
      auto add=[&](F v){
         assert(residue(v,2)==::one);
         for(int a:v)x=x*2+((a&2)!=0);
      };
      for(int h=1;h<8;h++)add(times2(act(h,z),u,4));
      add(times2(z,power(c,23,4),4));
      return x;
  }
  A cube(F z,const Mat&C,int n){
     A u{};
     for(int g=0;g<8;g++)u[g]=pos(act(g,z),pc6(C[g],n));
     return u;
  }
  Item& load(int i){
      auto[it,fresh]=D.try_emplace(i);
      auto &b=it->second;if(!fresh)return b;
      auto&d=B.rows[i];
      auto c=local_row(d.x);int h=d.n;int mask=d.mask;
      int seen=0;
      for(int k=0;k<8;k++)if(!(seen>>k&1)){
          b.points.push_back(k);
          for(int a=0;a<8;a++){
             bool all=true;
             for(int l=1;l<8;l++)if(mask>>l&1&&sign(l^2,a)<0)all=false;
             if(all)seen|=1<<(a^k);
          }
      }
      assert(int(b.points.size())==d.s);
 
      for(auto&[z,m]:P.get(h,mask)){
         if(residue(z,2)!=residue(pc6(c[0],h),2))continue;
         b.V[cube(z,c,h)].emplace_back(z,m);
      }
      return b;
  }
  Joint(Pu&P,const XList&B,const Traits&t):P(P),B(B),t(t){
      for(auto z:P.beta)beta[cube(z,t.C,0)].emplace_back(z,0);
  }
  bool allowed(const F&b,const Mat&C,int n,const F&y){
      auto u=times2(b,power(pc6(t.C[0],0),23,4),4);
      auto v=times2(y,power(pc6(C[0],n),23,4),4);
      return parity6(v-u)==F{};
  }
  vector<pair<QP,int>> W[4];
  // Sums on one set modulo eight and intersections modulo four.
  bool parity(){
      for(int i=0;i<4;i++){
         auto&x=W[i];int m=x.size();
         QP c=0;
         for(auto[a,z]:x)c|=a;
         assert(m<=32);
         vector<unsigned> A;
         QP q=c;
         while(q){
             auto t=q&(-q);q-=t;
             int score=0;unsigned v=0;
             for(int a=0;a<m;a++)if(x[a].first&t)score+=x[a].second,v|=1u<<a;
             if(score%8)return false;
             if(find(A.begin(),A.end(),v)==A.end())A.push_back(v);
         }
         for(int j=0;j<(int)A.size();j++)for(int h=0;h<j;h++){
            int score=0;unsigned v=A[j]&A[h];
            while(v){score+=x[__builtin_ctz(v)].second;v&=v-1;}
            if(score%4)return false;
         }
      }
      return true;
  }
  ll tests=0,passes=0; int mask[64]{};
  bool pass(const Path&v){
      if(!parity())return false;
      int i=0;
      while(i<int(v.size())&&!(B.rows[v[i]].t[4]==2&&B.rows[v[i]].s==8))i++;
      int bit=i<int(v.size())?mask[i]&255:255;
      ++passes;
      // The only possible signature indices are 3,5,6.
      assert(i<int(v.size())&&bit&&!(bit&~104));
      assert(B.rows[v[i]].n==4&&t.b[4]==16);
      // All three fail the indicator or the angular test.
      return false;
  }

  bool rec(const Path&v,int i,QP b,const F&y){
      if(i==int(v.size())){++tests;return pass(v);}
      auto&d=B.rows[v[i]];auto&u=load(v[i]);
      auto c=local_row(d.x);
      for(auto&[a,m]:u.V){
          assert(m.size()==1);
          if((!i&&!(m.front().second>>8))||!allowed(y,c,d.n,m.front().first))continue;
          int l=0;int pos=W[0].size();
          for(int g:{0,1,4,5}){
            for(int h:u.points){
                int s=0;
                for(int k=2;k<6;k++)s+=d.t[k]*sign(label[k],h^g);
                s*=sign(2,h)*d.t[2];
                assert(!(s%2));
                W[l].emplace_back(a[h]^b,s/2);
            }
            l++;
          }
          mask[i]=m.front().second; if(rec(v,i+1,b,y))return true;
          for(auto&w:W)w.resize(pos);
      }
      return false;
  }
  bool test(const Path&v){
     assert(t.w==3&&v.size()<=64);
     for(int i:v)assert(B.rows[i].n<=12);
     for(auto&[a,m]:beta){
        assert(m.size()==1);for(int g=1;g<8;g++)assert(a[g]==a[0]);
        for(auto&w:W)w.clear();
        if(rec(v,0,a[0],m.front().first))return true;
     }
     return false;
  }
};
struct Check {
   Restrict R;
   map<pair<int,Basis>,Low> systems;
   map<int,Leading> leading;
   map<int,Uniform> spaces;
   map<int,Pu> joint;
   ll extra=0,tested=0,survive=0;
   map<int,Parity> parity;
   map<tuple<int,int,int,F,F>,bool> cache;
   ll n=0,kept=0,raw=0,hit=0,lifts=0,excluded=0;
   bool check(const Basis&E,int e,const Traits&t,Low u){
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
           if(h[1])candidates.emplace_back(k,h[1]);
           m.push_back({h[0],0});Y[k++]=d;
       }
       Y.resize(k);
       if(candidates.empty())return false;
       Select T(t,B,m);
       Bits Q(parity.try_emplace(e,E).first->second,B,t);
       auto&U=spaces.try_emplace(e,E).first->second;
       optional<Linear<32>> X;
       Joint J(joint.try_emplace(e,E).first->second,B,t);
       // Mark one leading group at a time. Every other group can use
       // the unrestricted parity choices, including leading ones.
       for(auto [i,h]:candidates){
           m[i][1]=h;
           bool ok=T.search([&](const Path&a){
               ++raw;
               if(!Q.test(a))return false;
               ++hit;
               if(!X)X.emplace(U,t,B);
               if(!X->ok(a))return false;
               ++extra;return J.test(a);
           });
           assert(T.complete);
           assert(!ok);
           m[i][1]=0;
       }
       tested+=J.tests; survive+=J.passes;
       return false;
   }
   bool possible(const vector<Basis>&O,const LowRecord&r,const Signed&a){
       F b=mass(r);assert(bmin(b)==3&&b[2]==8);
       assert(b[3]==0&&((b[4]==8&&b[5]==16)||
              (b[4]==16&&(b[5]==8||b[5]==24))));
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

          auto[p,add]=cache.try_emplace(make_tuple(a.pos,e,w,t.X,signs(b,a)),false);
          if(add)p->second=check(E,e,t,u);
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
              assert(false);
           }
           a.write(o);++kept;
       }
       o.close();assert(o&&f.eof()&&n==8320&&lifts==246);
       cout<<"Joint "<<extra<<" "<<tested<<" "<<survive<<endl;
       cout<<"Coordinate test "<<raw<<" "<<hit<<endl;
       cout<<"Lifts "<<lifts<<" excluded "<<excluded<<" leaves "<<kept<<endl;
   }
};
}
#ifndef OCTMULTISEVENBITS_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);
    sevenbits120::Check check;
    check.run(argv[1],argv[2],argv[3]);
    return 0;
}
#endif
