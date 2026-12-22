// Three further pairs. Local and global moments of both integral supports.
// C++17 with assertions. Inputs: catalog of octmultisplit and signed
// records and flags of octmultipairsaturate. Outputs: records and flags.
#define OCTMULTIPAIRSATURATE_INCLUDE
#include "octmultipairsaturate.cc"

namespace pairwhole120 {
using namespace saturate120;
using saturate120::Gram;
using saturate120::Grid;
using saturate120::Matrix;
using R=System::Row;
constexpr int M=System::m;
 template<class Fn>void masks(int i,int j,Fn fn){
   set<pair<int,int>> masks;
   for(int l:{i,j}){
     masks.emplace(1<<l,1);
     for(int d=1;d<8;d++)if(d!=l)masks.emplace((1<<l)|(1<<d),2);
     for(int h=1;h<8;h++){
       int m=0;for(int t=1;t<8;t++)if(::sign(t^l,h)>0)m|=1<<t;
       masks.emplace(m,4);
     }
   }
   masks.emplace(254,8);
   for(auto[m,s]:masks)fn(m,s);
 }

// A group retains s,m,n,a,b. The mask m is augmented later with
// the local residue after removing the power of two.
struct Project {
  int i,j,r,t;
  Matrix G;
  System B;
  Project(const Grid&u,const Matrix&g):i(u.i),j(u.j),r(u.k),t(u.l),G(g),B(u.system(g)){}
  bool okx(int k,int w,int x,int y){
      ll a=G[k].xx-w*x*x,b=G[k].uu-w*y*y,c=G[k].xu-w*x*y;
      return a>=0&&b>=0&&a*b>=c*c;
  }
  struct Search{
     int s,m,a,b; Project&Q;
     Tri<21> T{M};
     F x{},lim{};
     Search(Project&Q,int s,int m):s(s),m(m),Q(Q){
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
           if(n>14+4*ord2(a+b))return false;
           if(a!=b&&n>14+4*ord2(abs(a-b)))return false;
           // Ratios all one modulo 2.
           for(int g=1;g<8;g++)if(PS::sval(u[0]-u[g])<n+4)return false;
           return fn(x,u,n,m,s,a,b);
        }
        auto&z=T.A[18-k];U w=-64*(a*z[19]+b*z[20]);
        for(int i=0;i<k;i++)w-=x[i]*z[18-i];
        w&=M-1;int d=z[18-k];if(w%d)return false;
        int step=M/d,p=lim[k];
        for(x[k]=-p+rem2(int(w/d)+p,step);x[k]<=p;x[k]+=step){
           if((k==Q.r||k==Q.t)&&!Q.okx(k,s,x[k],64*(k==Q.r?a:b)))continue;
           if(rec(k+1,fn))return true;
        }
        return false;
     }
     template<class Fn>void each(Fn&fn){
       for(a=0;s*a*a<=8;a++)for(b=0;s*b*b<=8;b++){
         if(!a&&!b)continue;
         if(a&&!(m>>Q.i&1))continue;if(b&&!(m>>Q.j&1))continue;
         if((64*(a*T.A[19][19]+b*T.A[19][20])%M)||(64*b*T.A[20][20]%M))continue;
         rec(0,fn);
       }
     }
  };
  template<class Fn>void each(Fn fn){
     masks(i,j,[&](int m,int ss){Search W(*this,ss,m);W.each(fn);});
  }
};

// Eight fixed linear combinations of congruences. A collision may
// retain additional rows. All lanes have modulus 128.
struct Key{
    using LL=uint64_t;
    static constexpr LL unit=0x0101010101010101ULL,bits=127*unit;
    LL x=0;
    Key operator+(Key b)const{return {(x+b.x)&bits};}
    Key operator-()const{return {(128*unit-x)&bits};}
    bool operator==(Key b)const{return x==b.x;}
    bool operator<(Key b)const{return x<b.x;}
};
struct Moment{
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

       int w=a*(a+b);
       for(int k=1;k<8;k++){
          take(z[k]*z[k]*U(2*w));
          take(z[k]*U(4*w));
       }
       for(int i=1;i<8;i++)for(int j=1;j<=i;j++){
          auto A=z[i],B=z[j];
          for(U x:{A.a,A.b,A.c,A.d})for(U y:{B.a,B.b,B.c,B.d})take(x*y*4*w);
       }
    }
    void gamma(const Mat&C,int g,int n,int a,int b){
       auto iv=C[g].inv();
       Z x=four120::Pair::shrink(Z{U(16*(a+b))},n)*iv;
       Z y=four120::Pair::shrink(Z{U(16*(a-b))},n)*iv;
       int w=a*(a+b);
       for(auto z:{x*x.bar(),x*y.bar(),y*y.bar()}){
          take(z*z*U(2*w));take(z*U(4*w));
          for(int l:{1,2,4})take((C[g^l]*iv-Z{U(sign(l,4))})*z*U(4*w));
       }
    }
    Key code()const{
       Key u;for(U x:v)u.x=u.x*256+(x&127);
       return u;
    }
};
using Tag=array<int,5>; // s,m,n,a,b
using Tags=vector<Tag>;
vector<int> repr(int m,int l){
    vector<int> A;
    bool v[256]={};
    for(int g=0;g<8;g++){
       int b=0;for(int k=1;k<8;k++)if((m>>k&1)&&sign(k^l,g)<0)b|=1<<k;
       if(!v[b])A.push_back(g);
       v[b]=true;
    }
    return A;
}
struct Opt{
    Tag t; F x; Key h;
    bool operator<(const Opt&v)const{return tie(t,x)<tie(v.t,v.x);}
};
using V=vector<Opt>;
int bit(const F&u);
struct Quick{
    set<Opt> R;int i,j,k,l;

    bool full;
    Quick(int i,int j,bool f=true):i(i),j(j),k(indexof(i)),l(indexof(j)),full(f){}
    void add(F x,Mat C,int n,int m,int s,int a,int b){
       if(!a)return;
       if((!full||(i!=7&&s==2))&&s*a*a==8)return;
       auto v=repr(m,i);
       assert(int(v.size())==s);
       for(int g:v)if(!b||sign(i^j,g)>0){
           for(int z=0;z<7;z++)if(x[z]&&sign(label[z]^i,g)<0){
              if(x[z]>0)return;
              break;
           }
       }
       for(auto&z:C)z=four120::Pair::shrink(z,n);
       Moment M;

       for(int g:v){
           M.add(C,g,a,b*sign(i^j,g));
           M.gamma(C,g,n,a,b*sign(i^j,g));
       }
       int tag=m+(n%4?0:256*bit(four120::Space::cv(C[0])));
       R.insert({{s,tag,n,a,b},x,M.code()});
    }
    struct Small{
        Key h;int d;
        bool operator<(const Small&v)const{return tie(h,d)<tie(v.h,v.d);}
    };
    struct Sum{
        V items; int cost=0; F sq{};
        bool odd=false;
    };
    map<Small,vector<Sum>> med;
    V items;set<Tags> plans;
    void rec(const Matrix&G,int w,int first,Small id,Sum&L){
       if(!w){med[id].push_back(L);return;}
       for(int b=first;b<items.size();b++){
          auto&z=items[b];auto[s,m,n,u,v]=z.t;
          int wt=s*u*u;
          if(wt>w||L.cost+s*v*v>8)continue;
          bool ok=true;
          for(int k=0;k<7;k++)if(L.sq[k]+s*z.x[k]*z.x[k]>G[k].xx){ok=false;break;}
          if(!ok)continue;
          Sum q=L;q.items.push_back(z);q.cost+=s*v*v;q.odd|=(u^v)&1;
          for(int k=0;k<7;k++)q.sq[k]+=s*z.x[k]*z.x[k];
          rec(G,w-wt,b,{id.h+z.h,id.d+s*u*z.x[k]},q);
       }
    }
    bool solve(const Matrix&G,int X){
       for(auto&z:R){
          auto[s,m,n,a,b]=z.t;
          if(s*a*a==8){
             if(z.h==Key{}&&s*a*z.x[k]==8*X&&s*b*b!=8)plans.insert({z.t});
          }else items.push_back(z);
       }
       Sum u;rec(G,4,0,{{},0},u);
       for(auto&[id,v]:med){
          Small t{-id.h,8*X-id.d};if(t<id)continue;
          auto it=med.find(t);if(it==med.end())continue;
          for(auto&x:v)for(auto&y:it->second){
             if(x.cost+y.cost>8)continue;
             if(x.cost+y.cost==8&&!x.odd&&!y.odd)continue;
             bool ok=true;
             for(int k=0;k<7;k++)if(x.sq[k]+y.sq[k]>G[k].xx){ok=false;break;}
             if(!ok)continue;
             Tags p;
             for(auto&z:x.items)p.push_back(z.t);
             for(auto&z:y.items)p.push_back(z.t);
             sort(p.begin(),p.end());plans.insert(p);
          }
       }
       return plans.size();
    }
};

// Universal list for a group of size eight. The shift i xor j is
// immaterial for this test, since the second column then vanishes.
constexpr int at[]={0,2,4,6,1,3,5,7};
int signature(int m){
   int g=six120::C.masks[m].sig;
   if(g&1)g^=255;
   for(int k=1;k<8;k++){
      int v=0;for(int a=1;a<8;a++)if(sign(a,k)<0)v|=1<<a;
      if(g==v)return k;
   }
   return 0;
}
int bit(const F&u){
   int m=0;for(int i=0;i<8;i++)m|=(u[i]&1)<<i;return m;
}
bool invariant(F z){
   for(int h:{1,2,4})if(residue(z-act(h,z),2)!=F{})return false;
   return true;
}
struct Universal{
   struct Item{
      F z;int k,m;bool lead;
   };
   map<array<int,3>,vector<int>> ids;
   vector<Item> pool;
   int tested=0,success=0;
   static int value(int u){return (u&15)?lowbit(u&15):16;}
   void add(F z){
      ++tested;
      if(!six120::C.good(z,0,false))return;
      auto p=second120::profile(z,0,false);assert(p);
      int m=p->first,k=signature(m);
      if(k==0)++success;
      int id=pool.size();bool lead=leading2(m,p->second);
      pool.push_back({z,k,m,lead});
      auto v=radical(z);
      for(int i:{2,3,7}){
         if(i==k)continue;
         if(i==2&&!lead)continue;
         if(i==3&&(m&2))continue;
         ids[{i,bit(z),value(v[at[i]])}].push_back(id);
      }
   }
   bool allowed(F z){
      if(!invariant(z))return false;
      F d[8];auto inv=power(z,95,16);
      for(int k=1;k<8;k++){
         auto x=d[k]=times2(inv,act(k,z),16)-sign(k,4)*::one;
         if(radical(x)[0]%16)return false;
         for(int l=1;l<=k;l++)if(radical(times2(x,d[l],32))[0]%(l==k?32:16))return false;
      }
      return true;
   }
   Universal(){
      int base=0;
      for(int i=0;i<131072;i++){
         F z{};int t=i;
         for(int j:{1,2,3,5,6}){z[j]=t&7;t>>=3;}
         z[7]=2*t+((z[5]+z[6])&1);
         z[0]=rem2(1-z[1]-z[2]-z[3],8);
         z[4]=rem2(-2*(z[0]+2*z[2]+z[6]),8);
         assert(res(z)==1&&tr(z)%8==0);
         if(!allowed(z))continue;
         ++base;
         for(int l=0;l<64;l++){
            F y=z;int b=l;
            for(int j:{1,2,3,5,6,7}){y[j]+=8*(b&1);b>>=1;}
            y[0]=rem2(1-y[1]-y[2]-y[3],16);
            y[4]=rem2(-2*(y[0]+2*y[2]+y[6]),16);
            add(y);
         }
      }
      cout<<"Universal "<<base<<" "<<tested<<" "<<pool.size()<<" "<<success<<endl;
   }
};
struct Global{
   int i,j;
   Basis W;
   const Universal&A;
   set<int> target;
   map<pair<int,int>,bool> regulars;
   Global(int i,int j,const Basis&E,const Universal&A):i(i),j(j),W(doubled(E)),A(A){
      induction(W).each([&](F z){
         z=residue(z,16);
         if(!six120::C.good(z,0,true))return false;
         assert(residue(z,2)==::one);
         auto p=second120::profile(z,0,true);assert(p&&p->first==0);
         int k=radical(z)[at[i]];
         target.insert(Universal::value(k));
         return false;
      });
      assert(!target.empty());
   }
   bool regular(int n,int b){
      auto[it,fresh]=regulars.try_emplace(make_pair(n,b));
      bool&v=it->second;if(!fresh)return v;
      assert(n%4==0&&n<=12);
      auto R=kernel(W,254);
      for(int k=0;k<n;k++)cut(R);
      auto d=power(residue(half(power(rho,4,32)),16),n/4,16);
      Lattice L(16);for(auto r:R)L.add(times2(d,r,16));
      for(int m=1;m<=16;m*=2){
         if(!target.count(Universal::value(m*(1<<(n/4)))))continue;
         auto it=A.ids.find({i,b,m});if(it==A.ids.end())continue;
         for(int id:it->second)if(L.contains(A.pool[id].z))return v=true;
      }
      return v=false;
   }
   using Terms=map<section120::Vec,set<pair<int,int>>>; // value, flag
   map<Tag,Terms> one;
   const Terms& get(Tag u){
      auto[it,fresh]=one.try_emplace(u);auto&B=it->second;
      if(!fresh)return B;
      auto [s,tag,n,a,b]=u;int m=tag&255,bit0=tag>>8;
      assert((s==4||s==2)&&!(n%4));
      auto R=kernel(W,m);
      for(int k=0;k<n;k++)cut(R);
      Slice S(R,n);if(s==2)for(int&v:S.v)v-=4;
      auto d=power(residue(half(power(rho,4,64)),32),n/4,32);
      S.each([&](F z){
         auto t=times2(d,z,32);
         if(bit(t)!=bit0||!invariant(t))return false;
         auto&v=find_entry(z,n,s==2?32:16);
         if(!v.good)return false;
         auto p=second120::profile(residue(t,16),0,false);assert(p);
         int k=signature(p->first);
         int r=s*a*(1<<(n/4))*radical(residue(t,32))[at[i]];
         int l=(i==2&&v.leading)||(i==3&&!(p->first&2))||i==7;
         int f=(r&63)?lowbit(r&63):64;
         B[v.values(Tag{s,a,b,0,n},i^j^2)].emplace(f,k+8*l);
         return false;
      });
      return B;
   }
   map<Tags,bool> table;
   bool allow(const Tags&t){
      auto[it,fresh]=table.try_emplace(t);
      auto&v=it->second;if(!fresh)return v;
      for(auto z:t)if(z[2]%4||z[0]==1)return v=true;
      if(t.size()==1&&t[0][0]==8)return v=regular(t[0][2],t[0][1]>>8);
      for(auto z:t)if(get(z).empty())return false;
      int cost=1;
      for(auto z:t){if(get(z).size()>100000/cost)return v=true;cost*=int(get(z).size());}
      vector<pair<int,int>> st;
      auto rec=[&](auto&rec,int pos,section120::Vec h,int w)->bool{
         if(pos==int(t.size())){
            bool led=false;int cnt=0,sg=0;
            int d=w;
            for(auto [a,b]:st){
               led|=b&8;
               cnt+=(b&7)==i;sg+=(b&7)==0;
            }
            if(!led||(cnt==1&&!sg))return false;
            for(int m:target){
               int t=min(64,m*8),u=min(d,t),c=u==t;
               if(u==64)return true;
               for(auto p:st)c+=p.first==u;
               if(c%2==0)return true;
            }
            return false;
         }
         auto&D=get(t[pos]);
         auto aux=[&](const pair<const section120::Vec,set<pair<int,int>>>&b){
            for(auto [d,f]:b.second){
               st.emplace_back(d,f);
               if(rec(rec,pos+1,add(h,b.first),min(w,d)))return true;
               st.pop_back();
            }
            return false;
         };
         if(pos+1==t.size()){
            auto z=D.find(neg(h));return z!=D.end()&&aux(*z);
         }
         for(auto&v:D)if(aux(v))return true;
         return false;
      };
      return v=rec(rec,0,{},64);
   }
};

int bitshape(const Tags&t){
    if(t.size()==1&&t[0][0]==8)return 1;
    if(t.size()==2&&t[0][0]==4&&t[1][0]==4)return 2;
    return 4;
}
Tags overlap(const Tags&t,bool swapab){
    Tags v;
    for(auto z:t)if(z[4]){
        if(swapab)swap(z[3],z[4]);
        v.push_back(z);
    }
    sort(v.begin(),v.end());return v;
}
bool odd(const Tags&t){
    for(auto z:t)if((z[3]+z[4])&1)return true;
    return false;
}

// Use each orientation to bound the other support.
struct Joint{
    Project P;
    Quick I,J;
    int result=0,initial=0;
    set<Tags> left,right;
    Joint(const Grid&G,const Matrix&g,const Signed&a,Global&gi,Global&gj)
        :P(G,g),I(P.i,P.j,P.i!=2||P.j!=7),J(P.j,P.i){
        P.each([&](F x,Mat u,int n,int m,int s,int b,int d){
            I.add(x,u,n,m,s,b,d);J.add(x,u,n,m,s,d,b);return false;
        });
        if(!I.solve(g,a.xy[G.k])||!J.solve(g,a.xy[G.l]))return;
        for(auto&t:I.plans)for(auto&w:J.plans){
            if(!odd(t)&&!odd(w))continue;
            if(overlap(t,false)!=overlap(w,true))continue;
            initial=1;
            if(!gi.allow(t)||!gj.allow(w))continue;
            left.insert(t);right.insert(w);
            result|=bitshape(t)|(bitshape(w)<<3);
        }
    }
};
struct Indices{
    array<int,9> hv{};
    array<R,System::N> h;
    Indices(const Grid&G,const Matrix&M,const Signed&a):h(G.system(M).T.A){
       for(int k=0;k<7;k++)hv[k]=M[k].xx;
       hv[7]=a.xy[G.k];hv[8]=a.xy[G.l];
    }
    bool operator<(const Indices&r)const{return tie(hv,h)<tie(r.hv,r.h);}
};
void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream f(argv[2],ios::binary),g(argv[3],ios::binary);
    ofstream dst(argv[4],ios::binary),fl(argv[5],ios::binary);
    assert(f&&g&&dst&&fl);
    Universal U;
    map<int,Check> checks;
    map<F,Global> B;
    Clip c;
    map<pair<int,int>,Grid>T;
    map<pair<int,int>,map<Indices,pair<int,int>>> saves;
    map<int,array<int,12>> counts;
    set<tuple<int,int,int>> forms;
    Signed a;
    int all=0,keep=0,systems=0;
    set<int> P,I;set<Basis> E;
    while(a.read(f)){
        int b=g.get();assert(b==1||b==2);all++;
        auto&r=L.at(a.pos-1);int h=pairmask(r);auto&v=counts[h];
        int flag=64;
        if(b==1){
            v[0]++;
            int e=c.tighten(r,a,other_label(h));
            auto&Z=c.E[e];
            assert(checks.try_emplace(e,Z).first->second.allowed==200);
            auto p=make_pair(a.pos,e);
            auto&k=T.try_emplace(p,h,r,O.at(r.id),Z).first->second;
            auto A=matrix(r,a);
            auto&gi=B.try_emplace(F{e,k.i,k.j},k.i,k.j,Z,U).first->second;
            auto&gj=B.try_emplace(F{e,k.j,k.i},k.j,k.i,Z,U).first->second;
            auto[j,fresh]=saves[p].try_emplace(Indices(k,A,a));
            if(fresh){
                systems++;
                Joint u(k,A,a,gi,gj);
                j->second={u.initial,u.result};
                if(h==9)for(auto&t:u.left){
                    assert(t.size()==2&&t[0][0]==4&&t[1][0]==4);
                    for(auto z:t)forms.emplace(z[1]&255,z[2],z[4]);
                }
            }
            auto C=local_row(column(r,a));
            for(auto&z:C)assert((z-four120::Z{1}).div(2));
            v[1]+=j->second.first;
            flag=j->second.second;
            if(!flag)continue;
            v[2]++;
            for(int t=0;t<6;t++)if(flag>>t&1)v[3+t]++;
        }else ++v[9];
        P.insert(a.pos);E.insert(r.E);I.insert(r.id);
        a.write(dst);fl.put(char(flag));keep++;
    }
    assert(all==90876&&f.eof()&&g.get()==-1);
    dst.close();fl.close();assert(dst&&fl);
    for(auto&[h,v]:counts){
        cout<<"Pair "<<h;for(int i=0;i<10;i++)cout<<" "<<v[i];cout<<endl;
    }
    for(auto [m,n,a]:forms)cout<<"Form "<<m<<" "<<n<<" "<<a<<endl;
    cout<<"Both "<<T.size()<<" "<<B.size()<<" "<<c.E.size()<<" "<<systems<<" "
        <<keep<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRWHOLE_INCLUDE
int main(int argc,char**argv){
    assert(argc==6);
    pairwhole120::run(argv);
}
#endif
