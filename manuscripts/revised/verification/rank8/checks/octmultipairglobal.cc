// Group types from weighted moments at the nonintegral pair (2,3).
// C++17 with assertions. Same inputs as octmultipairresidue.
#define OCTMULTIPAIRLOCALSETS_INCLUDE
#include "octmultipairlocalsets.cc"
namespace pairglobal120 {
using namespace pairlocal120;
using pairlocal120::Grid;using pairlocal120::Matrix;
using Vec=section120::Vec;
Vec plusv(const Vec&a,const Vec&b){return section120::add(a,b,2);}
Vec negv(const Vec&a){return section120::neg(a,2);}
struct Shape{
   int s,m,n,b,a,d;
   bool operator<(const Shape&v)const{return tie(s,m,n,b,a,d)<tie(v.s,v.m,v.n,v.b,v.a,v.d);}
};
struct Type{
   int s,m,n,b,a,d,k;
   bool operator<(const Type&v)const{return tie(s,m,n,b,a,d,k)<tie(v.s,v.m,v.n,v.b,v.a,v.d,v.k);}
   int cap()const{return s*(4<<(n/2));}
   int cost()const{return s*max(a*a,d*d);}
   int family()const{return a?(d?0:1):2;}
};
ostream& operator<<(ostream&o,const Type&t){return o<<t.s<<"."<<t.m<<"."<<t.n<<"."<<t.b<<"."<<t.a<<"."<<t.d<<":"<<t.k;}
struct Residue{
   Vec x{};int u=128,v=128,g=0;
   bool operator<(const Residue&y)const{return tie(x,u,v,g)<tie(y.x,y.u,y.v,y.g);}
};
using Terms=map<Type,set<Residue>>;
// The low byte is the least power, capped at 128.
// The next bit records odd multiplicity below the cap.
int order(int x){return (x&127)?lowbit(x&127)+256:128;}
int combine(int x,int y){
    int a=x&255,b=y&255;
    if(a<b)return x;
    if(a>b)return y;
    return a|((x^y)&256);
}
struct Sections{
    Basis W;
    map<array<int,2>,set<Shape>> bins;
    int pos;
    Sections(const Basis&E,int p):W(doubled(E)),pos(p){
        int count=0;
        induction(W).each([&](F z){
            z=residue(z,16);
            if(!six120::C.good(z,0,true))return false;
            auto a=second120::profile(z,0,true);assert(a);
            assert(leading2(a->first,a->second));
            auto f=radical(z);assert(!(f[4]%8||f[6]%8));
            auto v=power(z,95,16);
            for(int h=1;h<8;h++){
                auto t=times2(v,act(h,z),16)-sign(4,h)*::one;
                assert(residue(t,4)==F{});
                F e{};for(int g:{0,2,4,6})e=e+act(g,t);
                assert(residue(e,16)==F{});
            }
            ++count;return false;
        });
        assert(count);
    }
    void add(const pairresidue120::Groups&u){
       for(auto&[t,x]:u){
           auto [s,m,n,a,d]=t;
           assert(s==2||s==4||s==8);
           assert(((a==1||a==2)&&a==d)||(a+d==2&&a*d==0));
           assert(4<=n&&n<=12&&n%4==0||n==0);
           int b=bit(four120::Space::cv(local_row(x)[0].divide(n/4)));
           bins[{m,n}].insert({s,m,n,b,a,d});
       }
    }
    Terms data(){
       Terms A;
       for(auto&[id,L]:bins){
          auto [m,n]=id;
          int s=L.begin()->s,q=s==8?16:32;
          for(auto&t:L)assert(t.s==s);
          auto K=kernel(W,m);assert(K.size()>=2);
          for(int i=0;i<n;i++)cut(K);
          Slice span(K,n);
          if(q==32)for(int&v:span.v)v-=4;
          F scale=power(residue(half(power(rho,4,2*q)),q),n/4,q);
          span.each([&](F z){
             z=times2(scale,z,q);
             int b=bit(z);
             if(none_of(L.begin(),L.end(),[&](const Shape&t){return t.b==b;}))return false;
             z=residue(z,q);
             if(!invariant(z)||!six120::C.good(residue(z,16),0,false))return false;
             auto y=second120::profile(residue(z,16),0,false);assert(y);
             int k=signature(y->first);assert(k&&(m>>k&1));
             if(s==8&&(k==2||k==3)&&(n!=4||pos!=12804))return false;
             if(s==2&&k==2)return false;
             bool lead=leading2(y->first,y->second);
             auto r=radical(z);
             F g[8];g[0]=::one;
             auto w=power(z,6*256-1,256);
             for(int h=1;h<8;h++)
                g[h]=residue(times2(act(h,z),w,256)-sign(4,h)*::one,256);
             for(auto t:L){
                if(t.b!=b)continue;
                int a=t.a,d=t.d,h=max(a,d);
                if(a&&!d&&k==3)continue;
                auto val=[&](int v,int j){
                   assert(!v||s*v*(1<<(n/4))*q>=128);
                   return order(s*v*(1<<(n/4))*r[j]);
                };
                auto x=section120::moments([&](int i,int j){
                   F v=radical(times2(g[i],g[j],256));
                   int r=s*h*h*v[0],t=s*a*d*v[2];
                   assert(!(r%8||t%8));
                   return make_pair(r/8,t/8);
                },2);
                A[{s,m,n,b,a,d,min(k,4)}].insert({x,val(a,4),val(d,6),int(a&&lead)});
             }
             return false;
          });
       }
       return A;
    }
};
struct S{
  array<int,8>a{};int n=0,c=0,m=0,h=0,odd=0,u=0,v=0,p=1,q=1;
  void append(int i,const Type&t){
     assert(n<8&&!(t.s*t.a%4)&&!(t.s*t.d%4));a[n++]=i;
     c+=t.cost();m+=t.cap();
     odd|=t.a&1;
     if(t.k<4)h|=!!t.a+2*!!t.d;
     if(t.k==2||t.k==3)h|=4;
     if(t.k==2&&t.a){int d=t.s*t.a/4;u+=d;p=p|(p<<d);}
     if(t.k==3&&t.d){int d=t.s*t.d/4;v+=d;q=q|(q<<d);}
  }
};
struct DB{
  using Key=vector<int>;
  vector<Type>P;
  vector<vector<Residue>> Q;
  vector<S>C[3][5];
  map<Key,vector<Residue>> mem;

  void rec(int k,int i,S t){
    if(t.c%8==0)C[k][t.c/8].push_back(t);
    if(t.c==32)return;
    for(int j=i;j<P.size();j++)if(P[j].family()==k){
       auto&v=P[j];
       if(t.c+v.cost()>(k?24:32)||t.m+v.cap()>736)continue;
       S u=t;u.append(j,v);rec(k,j,u);
    }
  }
  const vector<Residue>& list(Key t){
      auto [it,fg]=mem.try_emplace(t);
      auto&R=it->second;
      if(!fg)return R;
      if(t.empty()){R.push_back(Residue{});return R;}
      int i=t.back();t.pop_back();
      const auto&L=list(t);
      for(auto&u:L)for(auto&v:Q[i]){

         R.push_back({plusv(u.x,v.x),combine(u.u,v.u),combine(u.v,v.v),u.g|v.g});
      }
      sort(R.begin(),R.end());
      R.erase(unique(R.begin(),R.end(),[](const Residue&a,const Residue&b){return !(a<b)&&!(b<a);}),R.end());
      return R;
  }

  bool allow(const S&a,const S&b,const S&c){
     auto gets=[&](const S&t)->const vector<Residue>&{return list(Key(t.a.begin(),t.a.begin()+t.n));};
     auto&L=gets(a);auto&R=gets(b);auto&W=gets(c);
     for(auto&x:R)for(auto&y:W){
       if(x.x!=y.x)continue;
       Vec t=negv(x.x);
       for(auto it=lower_bound(L.begin(),L.end(),Residue{t,0,0,0});it!=L.end()&&it->x==t;it++){

          if(combine(x.u,it->u)>=256||combine(y.v,it->v)>=256)continue;
          if(!(x.g|y.g|it->g))continue;
          return true;
       }
     }
     return false;
  }
  static int mask(int a,int b){
      int d=0;while(b){d|=a<<__builtin_ctz(b);b&=b-1;}return d;
  }
  template<class Action>void run(int id,const Sections&K,const Terms&W,Action act){
     for(auto&[t,v]:W){P.push_back(t);Q.emplace_back(v.begin(),v.end());}

     for(int i=0;i<3;i++)rec(i,0,S{});
     long long bal=0,pass=0;
     for(int k=1;k<=4;k++){
        for(auto&a:C[0][k])if(a.odd)for(auto&b:C[1][4-k]){
           int n=a.u+b.u;if(n&1||!(mask(a.p,b.p)>>(n/2)&1))continue;
           if(a.m+b.m>736)continue;
           for(auto&c:C[2][4-k]){
              if(a.m+b.m+c.m>736)continue;

              if((a.h|b.h|c.h)!=7)continue;
              int m=a.v+c.v;if(m&1||!(mask(a.q,c.q)>>(m/2)&1))continue;
              bal++;
              if(!allow(a,b,c))continue;
              pass++;
              assert(id==12804);
              vector<Type>U;
              int matches=0,tag=0;
              for(auto l:{&a,&b,&c})for(int i=0;i<l->n;i++){
                 Type t=P[l->a[i]];
                 U.push_back(t);
                 if(t.k==2||t.k==3){
                    assert(t.s==8&&t.n==4&&t.m==254&&t.a==1&&t.d==1&&t.b==1);
                    assert(!tag||tag==t.k);tag=t.k;matches++;
                 }
              }
              assert(matches==2);
              act(id,K,U);
           }
        }
     }
     cout<<"Global "<<id<<" "<<bal<<" "<<pass<<endl;
  }
};
template<class Action>void run(char**argv,Action act){
    map<int,Sections> R;
    pairresidue120::each(argv,[&](int id,int e,const LowRecord&r,const Signed&a,const Grid&G,const Matrix&M,const Basis&E,const Basis&O,pairresidue120::Groups&u){
       auto&K=R.try_emplace(a.pos,E,a.pos).first->second;
       assert(K.W==doubled(E));K.add(u);
    });
    for(auto&[p,Q]:R){DB d;d.run(p,Q,Q.data(),act);}
}
}
// Impose the equality of the two groups exchanged by duality.
namespace pairdoubleglobal120 {
using pairglobal120::S;
using pairglobal120::Sections;
using pairglobal120::Type;
using pairglobal120::Residue;
using pairglobal120::Terms;
using pairglobal120::plusv;
using pairglobal120::order;
using pairglobal120::DB;
bool paired(const Type&t){return t.k==2||t.k==3;}
// Recompute the least power after multiplying the contribution by two.
int twice(int v){return order(2*(v&255));}
struct Check{
  Terms terms;
  int tested=0,done=0;
  set<array<int,4>> kinds;
  void test(int pos,const Sections&K,const vector<Type>&U){
    assert(pos==12804);++tested;
    if(terms.empty()){
       auto D=K;
       terms=D.data();
    }
    DB db;S part[3]{};int rep=0;
    for(auto&t:U){
       if(paired(t)&&rep++)continue;
       S&z=part[t.family()];
       z.a[z.n++]=db.P.size();
       db.P.push_back(t);
       vector<Residue>u;
       for(auto&r:terms.at(t)){
          if(paired(t))u.push_back({plusv(r.x,r.x),twice(r.u),twice(r.v),r.g});
          else u.push_back(r);
       }
       db.Q.push_back(u);
    }
    assert(rep==2);
    if(!db.allow(part[0],part[1],part[2]))return;
    ++done;
    array<int,4> code{};
    for(auto&t:U){
       assert(t.b==1&&t.a==t.d);
       if(paired(t)){code[0]=t.k;continue;}
       if(t.n==8){
          assert(t.s==4&&t.m==60&&t.a==2&&t.k==4&&U.size()==3);
          code[1]=-1;
       }else{
          assert(t.n==4&&t.a==1);
          if(t.s==4){
             assert(t.m==60&&t.k==4);++code[1];
          }else{
             assert(t.s==8&&t.m==254&&(t.k==1||t.k==4));
             ++code[t.k==1?2:3];
          }
       }
    }
    assert(kinds.insert(code).second);
  }
  void finish(){
    set<array<int,4>> expected{{3,-1,0,0}};
    for(int k:{2,3})for(int a=0;a<=2;a++)for(int b=0;a+b<=2;b++)
        expected.insert({k,4-2*(a+b),a,b});
    assert(tested==48&&done==13&&kinds==expected);
    cout<<"Duality "<<tested<<" "<<done<<endl;
  }
};
}
#ifndef OCTMULTIPAIRGLOBAL_INCLUDE
int main(int argc,char**argv){
   assert(argc==4);
   pairdoubleglobal120::Check test;
   pairglobal120::run(argv,[&](auto&...args){test.test(args...);});
   test.finish();
}
#endif
