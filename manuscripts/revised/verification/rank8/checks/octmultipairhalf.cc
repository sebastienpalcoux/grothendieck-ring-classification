// Pair (2,7) at valuation seven, with Y_120 nonzero.
// C++17, assertions required. Inputs: the octmultisplit catalog,
// the record file and flags from octmultipairtrace.
#define OCTMULTIPAIRWHOLE_INCLUDE
#include "octmultipairwhole.cc"
namespace half120{
using namespace pairwhole120;
using Grid=saturate120::Grid;
using pairwhole120::M;using pairwhole120::R;
using Project=pairwhole120::Project;
using Matrix=saturate120::Matrix;
using Moment=pairwhole120::Moment;
using Tag=pairwhole120::Tag;
using Key=pairwhole120::Key;
struct HProject {
  int i,j,r,t;
  Matrix G;
  System B;
  HProject(const Grid&u,const Matrix&g):i(u.i),j(u.j),r(u.k),t(u.l),G(g),B(u.system(g)){}
  bool okx(int k,int w,int x,int y){
      ll a=G[k].xx-w*x*x,b=G[k].uu-w*y*y,c=G[k].xu-w*x*y;
      return a>=0&&b>=0&&a*b>=c*c;
  }
  struct Search{
     int s,m,a,b; HProject&Q;
     Tri<21> T{M};
     F x{},lim{};
     Search(HProject&Q,int s,int m):s(s),m(m),Q(Q){
        auto L=Q.B;
        for(int k=0;k<7;k++){
           if(!(m>>label[k]&1))for(int t:{0,7,14})L.vanish(k+t);
           lim[k]=isqrt(Q.G[k].xx/s);
        }
        for(auto&r:L.T.A){
           R u{};int h=0;
           for(int k=7;k<21;k++)if(k!=14+Q.r&&k!=14+Q.t)u[h++]=r[k];
           for(int k=0;k<7;k++)u[18-k]=r[k];u[19]=r[14+Q.r];u[20]=r[14+Q.t];T.add(u);
        }
        T.reduce();
     }
     template<class Fn>bool rec(int k,Fn&fn){
        if(k==7){
           auto u=local_row(x);int n=PS::sval(u[0]);
           if(n!=PS::sval(u[4]))return false;
           if(n>14+4*ord2((a+b)/2))return false;
           if(a!=b&&n>14+4*ord2(abs(a-b)/2))return false;
           // Ratios all one modulo 2.
           for(int g=1;g<8;g++)if(PS::sval(u[0]-u[g])<n+4)return false;
           return fn(x,u,n,m,s,a,b);
        }
        auto&z=T.A[18-k];U w=-32*(a*z[19]+b*z[20]);
        for(int i=0;i<k;i++)w-=x[i]*z[18-i];
        w&=M-1;int d=z[18-k];if(w%d)return false;
        int step=M/d,p=lim[k];
        for(x[k]=-p+rem2(int(w/d)+p,step);x[k]<=p;x[k]+=step){
           if((k==Q.r||k==Q.t)&&!Q.okx(k,s,x[k],32*(k==Q.r?a:b)))continue;
           if(rec(k+1,fn))return true;
        }
        return false;
     }
     template<class Fn>void each(Fn&fn){
       for(a=0;s*a*a<=32;a++)for(b=a%2;s*b*b<=32;b+=2){
         if(!a&&!b)continue;
         if(a&&!(m>>Q.i&1))continue;if(b&&!(m>>Q.j&1))continue;
         if((32*(a*T.A[19][19]+b*T.A[19][20])%M)||(32*b*T.A[20][20]%M))continue;
         rec(0,fn);
       }
     }
  };
  template<class Fn>void each(Fn fn){
     masks(i,j,[&](int m,int ss){Search W(*this,ss,m);W.each(fn);});
  }
};

// Local congruences modulo 128. Use the same eight linear
// combinations throughout. Collisions can only retain more options.
struct HMoment{
    array<U,8> v{};int p=0;
    static const auto& matrix(){
       static auto X=[](){
          array<array<U,8>,1024> A{};
          U h=123456789;
          for(auto&r:A)for(U&x:r){h=h*1664525u+1013904223u;x=h>>25;}
          return A;
       }();return X;
    }
    void take(U val){
       assert(p<int(matrix().size()));
       if(val&127){auto&r=matrix()[p];for(int h=0;h<8;h++)v[h]+=val*r[h];}p++;
    }
    void take(Z v){
       take(v.a);take(v.b);take(v.c);take(v.d);
    }
    void add(const Mat&C,int g,int a,int b){
       p=0;
       auto iv=C[g].inv();
       Z z[11]{};
       z[0]=Z{1};
       for(int h=1;h<=7;h++)z[h]=C[g^h]*iv-Z{U(sign(h,4))};

       int w=a*(a+b)/2;
       for(int k=1;k<8;k++){
          take(z[k]*z[k]*U(w));
          take(z[k]*U(2*w));
       }
       for(int i=1;i<8;i++)for(int j=1;j<=i;j++){
          auto A=z[i],B=z[j];
          for(U x:{A.a,A.b,A.c,A.d})for(U y:{B.a,B.b,B.c,B.d})take(x*y*2*w);
       }
    }
    void gamma(const Mat&C,int g,int n,int a,int b){
       auto iv=C[g].inv();
       Z x=four120::Pair::shrink(Z{U(8*(a+b))},n)*iv;
       Z y=four120::Pair::shrink(Z{U(8*(a-b))},n)*iv;
       int w=a*(a+b)/2;
       for(auto z:{x*x.bar(),x*y.bar(),y*y.bar()}){
          take(z*z*U(w));take(z*U(2*w));
          for(int l:{1,2,4})take((C[g^l]*iv-Z{U(sign(l,4))})*z*U(2*w));
       }
    }
    Key code()const{
       Key u;for(U x:v)u.x=u.x*256+(x&127);
       return u;
    }
};
// Negative indicator constraints from octmultiquarterminus,
// without the Gram equations specific to those four active modes.
struct Negative:System{
    void half(const Basis&A){
        // Nonzero coefficient vectors of the rotations. The others vanish.
        Row K[4][4][7]{};
        for(int i=0;i<7;i++){
            K[0][0][i][i]=K[1][0][i][7+i]=1;
            if(i==6)K[2][0][i][20]=1;else if(i<2)K[2][1][i][14+i]=1;
            else if(i<6){
                K[3][1][i][14+i]=1;
                K[3][3][i][14+i]=i<4?U(-1):1;
            }
        }
        static auto R=lens::highmaps();
        for(auto a:A)for(int h=0;h<8;h++){
            F b=residue(act(h,a),m),X[4][2]{};
            for(int j=0;j<=3;j++){
                for(int r=0;r<2;r++){
                    F v{};for(int i=0;i<8;i++)v=v+b[i]*R[r][i];
                    X[j][r]=residue(v,m);
                }
                b=residue(act(5,times2(b,b,m)),m);
            }
            for(int d=0;d<=3;d++)for(int l=0;l<(1<<max(0,d-1));l++)for(int r=0;r<2;r++){
                Row u{};
                for(int j=0;j<=min(d,3);j++){
                    int q=1<<max(j-1,0);
                    int s=(j<d&&(j==0||!(l&q)))?-1:1;
                    for(int i=0;i<7;i++)for(int k=0;k<N;k++)
                        u[k]+=K[j][l%q][i][k]*U(X[d-j][r][i])*q*U(s)*(16>>d); // through eight, half the row
                }
                T.add(u);
            }
        }
        T.reduce();
    }
};

using Atom=pair<Tag,F>; // (size, mask, n, 2U_2, 2U_7), x
using Rows=vector<Atom>;
using Systems=map<Tags,set<Rows>>;

struct Half {
   int budget=0,sum=0;
   Key h{};
   F squares{};
   Rows used;
};
struct Support {
   Matrix gram;
   int axis;
   struct Item {Atom z;int cost,other;Key h;};
   vector<Item> pool;
   using Id=pair<Key,int>;
   map<Id,vector<Half>> med;
   map<Rows,vector<Rows>> pass;
   Support(Matrix gram,int axis):gram(gram),axis(axis){}
   void add(Atom z,Mat C){
      auto [s,m,n,a,b]=z.first;
      if(axis==7)swap(a,b);
      if(!a)return;
      int w=s*a*a;
      // Cost 32 on a support excludes any odd multiplier there.
      assert(w==4||w==8||w==16||w==32);
      if(w==32){assert(a%2==0);return;}
      auto T=repr(m,axis);assert(int(T.size())==s);
      for(auto&u:C)u=four120::Pair::shrink(u,n);
      HMoment M;
      for(int g:T){
         int d=b*sign(5,g);
         M.add(C,g,a,d);M.gamma(C,g,n,a,d);
      }
      pool.push_back({z,w,s*b*b,M.code()});
   }
   void rec(const Half&t,int rem,int first){
      if(!rem){med[{t.h,t.sum}].push_back(t);return;}
      for(int k=first;k<int(pool.size());++k){
         auto&w=pool[k];if(w.cost>rem||t.budget+w.other>32)continue;
         auto z=t;const auto&[p,x]=w.z;
         bool ok=true;
         for(int j=0;j<7;j++)if((z.squares[j]+=p[0]*x[j]*x[j])>gram[j].xx)ok=false;
         if(!ok)continue;
         z.budget+=w.other;
         z.h=z.h+w.h;
         z.sum+=p[0]*p[axis==2?3:4]*x[indexof(axis)];
         z.used.push_back(w.z);
         rec(z,rem-w.cost,k);
      }
   }
   void build(){
      rec({},16,0);
      for(auto&[k,v]:med){
         auto it=med.find({-k.first,-k.second});
         if(it==med.end()||it->first<k)continue;
         for(auto&u:v)for(auto&w:it->second){
            if(u.budget+w.budget>32)continue;
            bool ok=true;
            for(int i=0;i<7;i++)if(u.squares[i]+w.squares[i]>gram[i].xx)ok=false;
            if(!ok)continue;
            Rows over,single;bool odd=false;
            for(auto*t:{&u,&w})for(auto&a:t->used){
               if(a.first[3]%2)odd=true;
               (a.first[3]&&a.first[4]?over:single).push_back(a);
            }
            if(!odd)continue;
            sort(over.begin(),over.end());
            pass[over].push_back(single);
         }
      }
      med.clear();
   }
};
Systems local(const Grid&G,const Matrix&g){
   Support L(g,2),R(g,7);
   int count=0,odd=0;
   HProject(G,g).each([&](F x,Mat c,int n,int m,int s,int u,int v){
      int l=u?2:7;
      for(int h:repr(m,l))if(!u||!v||sign(5,h)>0)
         for(int j=0;j<7;j++)if(x[j]&&sign(label[j]^l,h)<0){
            if(x[j]>0)return false;
            break;
         }
      if(PS::sval(c[0]-c[2])<n+6)return false;
      if(n%4==0&&!invariant(four120::Space::cv(four120::Pair::shrink(c[0],n))))return false;
      ++count;odd+=u%2;
      Atom z={{s,m,n,u,v},x};
      L.add(z,c);R.add(z,c);
      return false;
   });
   L.build();R.build();
   Systems P;int num=0;
   for(auto&[comm,ls]:L.pass){
      auto it=R.pass.find(comm);if(it==R.pass.end())continue;
      for(auto&x:ls)for(auto&y:it->second){
         Rows z=comm;z.insert(z.end(),x.begin(),x.end());z.insert(z.end(),y.begin(),y.end());
         F sq{};Tags t;bool ok=true;
         sort(z.begin(),z.end());
         for(auto&[a,X]:z){
            for(int k=0;k<7;k++)if((sq[k]+=a[0]*X[k]*X[k])>g[k].xx)ok=false;
            t.push_back(a);
         }
         if(!ok)continue;
         for(auto&[a,X]:z){
            assert(a[0]>=2&&(a[2]==4||a[2]==8));
            assert(bit(four120::Space::cv(four120::Pair::shrink(local_row(X)[0],a[2])))==1);
         }
         num+=P[t].insert(z).second;
      }
   }
   cout<<"Local "<<count<<" "<<odd<<" "<<num<<" "<<P.size()<<endl;
   return P;
}
using Codes=pair<section120::Vec,section120::Vec>;
using Entry=tuple<Codes,int,int,bool>;
using Pattern=vector<pair<Tag,int>>;
using Matches=set<Pattern>;
struct GlobalSet {
   Basis W;
   map<Tag,map<int,set<Entry>>> entries;
   map<array<int,2>,set<F>> mixed;
   set<F> induction_rows;
   static int order(int a){return (a&255)?lowbit(a&255):256;}
   GlobalSet(const Basis&E):W(doubled(E)){
      induction(W).each([&](F z){
         z=residue(z,16);
         if(!six120::C.good(z,0,true))return false;
         assert(bit(z)==1);
         auto p=second120::profile(z,0,true);assert(p&&p->first==0);
         auto x=radical(z);
         for(int k:{2,7})assert(x[pairwhole120::at[k]]%16==8||x[pairwhole120::at[k]]%16==-8);
         induction_rows.insert(z);return false;
      });
      assert(!induction_rows.empty());
   }
   void prepare(const set<Tag>&all){
      map<pair<int,int>,Tags> bins;
      for(auto t:all)bins[{t[1],t[2]}].push_back(t);
      for(auto&[id,v]:bins){
         auto [m,n]=id;int s=v[0][0],q=s==8?16:32;
         auto R=kernel(W,m);assert(R.size()>=2);
         for(int k=0;k<n;k++)cut(R);
         Slice S(R,n);
         if(q==32)for(auto&u:S.v)u-=4;
         F unit=power(residue(half(power(rho,4,2*q)),q),n/4,q);
         S.each([&](F z){
            z=residue(z,q);auto w=times2(unit,z,q);
            if(bit(w)!=1||!six120::C.good(residue(z,16),n,false))return false;
            auto p=second120::profile(residue(w,16),0,false);assert(p);
            int k=signature(p->first);bool lead=leading2(p->first,p->second);
            assert(k&&(m>>k&1));
            if(lead)assert(m==254&&k==7);
            if(n==4&&(m!=254||lead))mixed[{m,k}].insert(residue(w,16));
            auto x=radical(w);
            F d[8];d[0]=::one;
            auto inv=power(w,6*256-1,256);
            for(int h=1;h<8;h++)
               d[h]=residue(times2(inv,act(h,w),256)-sign(h,4)*::one,256);
            for(auto t:v){
               auto [size,mask,r,a,b]=t;assert(size==s);
               auto moments=[&](int h){
                  return section120::moments([&](int i,int j){
                     F g=radical(times2(d[i],d[j],256));
                     int u=s*h*h*g[0],y=s*a*b*g[3]; // trivial and sqrt(15)
                     assert(u%16==0&&y%16==0);
                     return make_pair(u/16,y/16);
                  });
               };
               auto value=[&](int d,int h){
                  assert(!d||(s*d*(1<<(n/4))*q)>=256);
                  return order(s*d*(1<<(n/4))*x[pairwhole120::at[h]]);
               };
               entries[t][k].emplace(Codes{moments(a),moments(b)},value(a,2),value(b,7),lead);
            }
            return false;
         });
      }
   }
   struct Minimum {
      int d=128,odd=1;
      Minimum next(int x)const{
         if(x<d)return {x,1};
         if(x>d)return *this;
         return {d,1-odd};
      }
   };
   bool moments(const Pattern&v,int j,Codes z,Minimum a,Minimum b,bool lead){
      if(j==int(v.size()))return lead&&!a.odd&&!b.odd&&z==Codes{};
      auto&[t,l]=v[j];
      for(const auto&[y,h,k,r]:entries.at(t).at(l)){
         Codes u{section120::add(z.first,y.first),section120::add(z.second,y.second)};
         if(moments(v,j+1,u,a.next(h),b.next(k),lead||r))return true;
      }
      return false;
   }
   bool balance(const Pattern&p,int j,int a,int b){
      if(j==int(p.size()))return !a&&!b;
      auto&[t,k]=p[j];
      int u=k==2?t[0]*t[3]:0,v=k==7?t[0]*t[4]:0;
      return balance(p,j+1,a+u,b+v)||((u||v)&&balance(p,j+1,a-u,b-v));
   }
   Matches global(const Systems&P){
      set<Tag> all;
      for(auto&[t,S]:P)all.insert(t.begin(),t.end());
      prepare(all);
      Matches M;int counts=0;
      for(auto&[t,S]:P){
         if(t.back()[0]!=8)continue;
         Pattern v;
         auto rec=[&](auto&self,int j,bool leading)->void{
            if(j==int(t.size())){
               if(leading&&balance(v,0,0,0)){
                  ++counts;
                  if(moments(v,0,{},{},{},false))M.insert(v);
               }
               return;
            }
            for(auto&[k,b]:entries[t[j]]){
               if(j&&t[j]==t[j-1]&&k<v.back().second)continue;
               v.emplace_back(t[j],k);
               self(self,j+1,leading||(k==7&&t[j][0]==8));
               v.pop_back();
            }
         };
         rec(rec,0,false);
      }
      cout<<"Global "<<all.size()<<" "<<counts<<" "<<M.size()<<endl;
      return M;
   }
};
// A scalar coordinate product suffices for the possible duplicate.
int weighted(const F&z,const F&x,int size){
   auto C=local_row(x);
   int sum=0;
   for(int g:{0,2,5,7}){
      if((size==2||size==4)&&g>2)continue;
      auto d=C[g].divide(size?1:0);
      F w=times2(act(g,z),four120::Space::cv(d.inv()),16);
      assert(bit(w)==1);
      int weight=size==2?2:size?1:g?4:36;
      sum+=weight*w[2]*(w[2]+2*w[4]);
   }
   return sum%64;
}
void repeated(GlobalSet&B,const set<F>&I){
   F x{0,0,0,0,0,0,-4};
   for(auto&z:B.induction_rows)for(auto&k:I)assert(weighted(z,k,0)==0);
   for(auto [m,k,s]:vector<array<int,3>>{{20,4,2},{150,1,4},{150,4,4},{254,7,8}}){
      auto&rows=B.mixed.at({m,k});assert(!rows.empty());
      for(auto&z:rows)assert(weighted(z,x,s)==(s==8?48:0));
   }
}
void finish(const Systems&P,const Basis&E,const set<F>&ind){
   GlobalSet B(E);auto M=B.global(P);
   repeated(B,ind);
   for(auto&t:M){
      Tags u;cout<<"Match";
      for(auto&[z,k]:t){
         auto[s,m,n,a,b]=z;u.push_back(z);
         assert(n==4);
         cout<<" "<<s<<"."<<m<<"."<<a<<"."<<b<<":"<<k;
      }
      auto&Q=P.at(u);cout<<" ("<<Q.size()<<")"<<endl;
      for(auto&y:Q){
         for(auto&[z,x]:y){
            assert(x[6]%8!=0);
            assert(!z[3]||x[2]==0);
         }
         if(y.back().first[0]==8&&y.back()==y[y.size()-2]){
            const F x{0,0,0,0,0,0,-4};
            for(auto&z:y)assert(z.second==x);
         }
      }
   }
}
void run(char**argv){
   pairsieve120::init();
   auto L=catalog(argv[1]); auto O=basefour::orders(5,0);
   ifstream f(argv[2],ios::binary),g(argv[3],ios::binary);
   assert(f&&g);
   Clip c;Signed a;int n=0,hits=0;
   Matrix gram{};Grid *G=nullptr;
   map<pair<int,int>,Grid> hold;
   set<F> ind;Basis E{};
   while(a.read(f)){
      ++n;assert(g.get()==64);
      auto&r=L.at(a.pos-1);
      int h=pairmask(r);assert(h==3||h==9);
      if(h!=9||!a.xy[11])continue;
      int e=c.tighten(r,a,other_label(h));
      auto&o=O.at(r.id);
      auto&u=hold.try_emplace(make_pair(a.pos,e),h,r,o,c.E[e]).first->second;
      E=c.E[e];G=&u;++hits;
      assert(G->i==2&&G->j==7);
      F masses{8,16,-14,28,16,16,0,0};
      int cols[]={12,13,8,9,3,6,5,4};
      for(int k=0;k<8;k++)assert(r.p[cols[k]]==2048*masses[k]);
      assert(!r.p[7]&&a.xy[2]==0&&a.xy[5]==0&&a.xy[8]==0&&abs(a.xy[11])==8);
      auto A=matrix(r,a);
      if(hits==1){gram=A;gram[0].xx=6144;}
      for(int j=0;j<7;j++){
         assert(A[j].xx<=gram[j].xx);
         if(j==2||j==5)assert(A[j].xu==gram[j].xu&&A[j].uu==gram[j].uu);
      }
      // The system is unchanged by the relaxation on index one.
      auto B=G->system(A);
      assert(B.T.A==G->system(gram).T.A);
      Negative extra;extra.half(o);
      for(auto&z:extra.T.A)B.T.add(z);
      R row{};row[6]=System::m/8;
      assert(!B.T.add(row));
      ind.insert(column(r,a));
      auto C=local_row(column(r,a));
      for(int k=0;k<8;k++){
         assert((C[k]-Z{1}).div(2));
         assert(PS::sval(C[k]-C[k^2])>=6);
      }
   }
   assert(n==672&&f.eof()&&g.get()==-1&&hits==48&&hold.size()==1);
   assert(section120::Check(E).allowed==200);
   cout<<"Lifts "<<hits<<" "<<ind.size()<<endl;
   auto P=local(*G,gram);
   finish(P,E,ind);
}
}
int main(int argc,char**argv){assert(argc==4);half120::run(argv);}
