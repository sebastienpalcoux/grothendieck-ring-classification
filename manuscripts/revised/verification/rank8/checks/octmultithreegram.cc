// Local rotations and the two groups of four at valuation seven.
// C++17 with assertions. Read the split projection and threehalf lifts,
// write signed lifts and candidate pairs of rows.
#include "verification.hpp"
#include <limits>
#define OCTMULTITHREEHALF_INCLUDE
#include "octmultithreehalf.cc"
namespace threegram120 {
using namespace threehalf120;
using threehalf120::Z;
using four120::PS;

// Gram tests
struct Mat3{
   ll xx,zz,uu,xz,xu,zu;
   void sub(int s,int x,int z,int u){
       xx-=s*x*x;zz-=s*z*z;uu-=s*u*u;
       xz-=s*x*z;xu-=s*x*u;zu-=s*z*u;
   }
   bool psd()const{
       if(min({xx,zz,uu})<0)return false;
       if(xx*zz<xz*xz||xx*uu<xu*xu||zz*uu<zu*zu)return false;
       return xx*zz*uu+2*xz*xu*zu>=xx*zu*zu+zz*xu*xu+uu*xz*xz;
   }
};
struct Row{
   Shape t;
   F x{},z{},u{};
};
struct Gram{
   array<Mat3,7> g;
   Gram(const Task&t,const LowRecord&r,const Signed&a){
      for(int i=0;i<6;i++){
         ll B=t.b[i],A=32-B,X=a.xy[i],Y=a.xy[i+6];
         g[i]={8*(32*A-X*X),32*(32*B-Y*Y),128*A*B,-16*X*Y,32*B*X,-64*A*Y};
      }
      ll v=r.p[9]/2048,x=r.p[8]/2048;
      g[6]={64*(32+v+2*x)-8*x*x,8*(1024-v*v),0,8*x*(32-v),0,0};
   }
   bool take(const Row&d){
       for(int i:{6,0,1,2,3,4,5}){
           g[i].sub(d.t.s,d.x[i],d.z[i],d.u[i]);
           if(!g[i].psd())return false;
       }
       return true;
   }
};

struct Full {
 static constexpr int m=System::m;
 const Task&t;
 Shape s;
 Tri<21> L{m};
 U v[21]{};
 int lim[21]{};
 vector<Row> rows;
 Full(const Task&T,const Shape&B):t(T),s(B){
    auto u=t.z;
    for(int i=0;i<7;i++)if(!(s.mask>>label[i]&1))for(int j=0;j<3;j++)u.vanish(i+7*j);
    // z on seven modes, u on seven modes, x on seven modes.
    for(auto&r:u.T.A){
       System::Row w{};
       for(int i=0;i<21;i++)w[i]=r[(7+i)%21];
       L.add(w);
    }
    L.reduce();
    for(int i=0;i<6;i++){
       int w=t.b[i],y=t.y[i];
       lim[i]=isqrt(32*(32*w-y*y)/s.s);
       lim[i+7]=isqrt(128*(32-w)*w/s.s);
       if(i>=2)v[i+7]=U(32*s.unit[i]);
    }
    lim[6]=isqrt(8192/s.s);
 }
 static int center(U x){
    int u=x&(m-1);return u>=m/2?u-m:u;
 }
 void each(F x){
    for(int i=0;i<7;i++)v[i+14]=U(x[i]);

    rec(20);
 }
 static bool norm(F x,int n){
    auto p=local_row(x);
    return PS::sval(p[0])>n&&PS::sval(p[4])>n;
 }
 void rec(int j){
    if(j==6&&!norm(F{center(v[7]),center(v[8])},s.n))return;
    if(j<0){

       Row r;r.t=s;
       for(int i=0;i<7;i++){r.x[i]=center(v[i+14]);r.z[i]=center(v[i]);r.u[i]=center(v[i+7]);}
       if(!norm(r.z,s.n))return;
       rows.push_back(r);
       return;
    }
    auto&r=L.A[j];U y=0;
    for(int i=j+1;i<21;i++)y-=r[i]*v[i];
    y&=m-1;int q=r[j];if(y%q)return;
    if(j>=9){
       if((y-v[j]*q)&(m-1))return;
       rec(j-1);return;
    }
    int d=m/q,cap=lim[j];
    for(int x=-cap+rem2(int(y/q)+cap,d);x<=cap;x+=d){
       if(j>=2&&j<6&&abs(t.y[j])==16&&t.b[j]==16&&x!=-center(v[7+j])/2*signum(t.y[j]))continue;
       v[j]=U(x);rec(j-1);
    }
 }
};
// Global ratios. Store the weighted sums in 1, sqrt(3), phi, phi sqrt(3).
using VS=array<unsigned char,140>;
VS sum(VS x,const VS&y,int s=1){for(int i=0;i<140;i++)x[i]=(x[i]+s*y[i])&127;return x;}
VS global(const Kind&k,F z){
    F f[8];f[0]=::one;
    z=residue(z,16);auto inv=power(z,95,16);assert(times2(z,inv,16)==::one);
    for(int h=1;h<8;h++)f[h]=residue(times2(act(h,z),inv,16)-sign(h,4)*::one,16);
    VS out{};int at=0;
    for(int h=1;h<8;h++)for(int i=0;i<=h;i++){
       int m=h==i?1:2;
       F v{},u=times2(f[h],f[i],128);
       for(int g=0;g<8;g++){
          int p=4*((g==0)+(g==k.m))-sign(2,g);
          int q=2*p*(sign(2,g)+sign(k.B,g)+sign(k.C,g)-8*(g==0));
          v=v+q*act(g,u);
       }
       for(int j:{1,3,5,7})assert(!(v[j]*m%128));
       out[at++]=m*(v[0]+2*v[2])&127;
       out[at++]=m*v[2]&127;
       out[at++]=m*(v[4]+2*v[6])&127;
       out[at++]=m*v[6]&127;
    }
    return out;
}
VS off(const Kind&k,const Shape&s,const Entry&u){
    VS out{};int at=0;
    for(int h=1;h<8;h++)for(int i=0;i<=h;i++){
        int m=h==i?1:2;
        auto t=radical(times2(u.d[h],u.d[i],128));
        F a{};
        a[0]=2*s.a*s.a*s.s*t[0];
        auto set=[&](int l,int b){int j=l==3?2:l==6?1:3;a[j]=s.a*b*s.s*t[j];};
        set(k.B,s.b);set(k.C,s.c);
        for(int&x:a){assert(x%4==0);x/=4;}
        out[at++]=m*(a[0]-a[1])&127;out[at++]=m*(a[2]-a[3])&127;
        out[at++]=m*2*a[1]&127;out[at++]=m*2*a[3]&127;
    }
    return out;
}
using Marks=array<int,3>;
using Maps=map<VS,set<Marks>>;
int low(int n){return n%128?lowbit(n):128;}
struct Global{
    Kind k;Basis W;
    set<int> targets;
    map<Shape,Maps> by;
    map<Tags,Maps> bank;
    Global(const Basis&E,int h):k(h),W(doubled(E)){
       induction(W).each([&](F z){
          z=residue(z,16);
          if(six120::C.good(z,0,true)){
             assert(global(k,z)==VS{});
             targets.insert(low(8*radical(z)[4]));
          }
          return false;
       });
       assert(!targets.empty());
    }
    const Maps& solo(Shape s){
       auto[it,fresh]=by.try_emplace(s);
       auto&v=it->second;if(!fresh)return v;
       if(s.s==1){
          if(s.n%4!=2)return v;
          Entry u;u.good=u.leading=true;u.d[0]=::one;
          for(int i=1;i<8;i++)u.d[i]=(sign(i,2)-sign(i,4))*::one;
          v[off(k,s,u)].insert({low(s.a*(4<<(s.n/4))),1,1});
          return v;
       }
       auto R=kernel(W,s.mask);for(int j=0;j<s.n;j++)cut(R);
       Slice L(R,s.n);
       int q=s.s==2||s.b%2?32:16;
       int bound=max(q,(128/s.s)>>min(s.n/4,3));
       if(bound>16)for(auto&x:L.v)x-=4*ord2(bound/16);
       auto a=power(rho,s.n,128);
       L.each([&](F z){
          auto&u=find_entry(z,s.n,q);
          if(u.good){
             int d=low(s.s*s.a*radical(times2(a,z,128))[4]);
             v[off(k,s,u)].insert({d,1,u.leading});
          }
          return false;
       });
       return v;
    }
    // Minimum, parity of the number of minima, leading flag.
    static Marks join(Marks a,Marks b){
        int v=min(a[0],b[0]);
        return {v,(a[0]==v?a[1]:0)^(b[0]==v?b[1]:0),a[2]|b[2]};
    }
    const Maps& list(Tags t){
       assert(!t.empty());
       if(t.size()==1)return solo(t[0]);
       auto[it,fresh]=bank.try_emplace(t);
       auto&v=it->second;if(!fresh)return v;
       Shape s=t.back();t.pop_back();
       auto&a=solo(s);if(a.empty())return v;
       auto&b=list(t);
       for(auto&[x,r]:a)for(auto&[y,q]:b){
          auto&d=v[sum(x,y)];
          for(auto i:r)for(auto j:q)d.insert(join(i,j));
       }
       return v;
    }
    bool good(Tags t){
       for(auto&s:t)s.xa=0;
       sort(t.begin(),t.end(),[](auto&a,auto&b){return a.wt()==b.wt()?a<b:a.wt()<b.wt();});
       Tags p;int w=0;
       while(w<4){w+=t.back().wt();p.push_back(t.back());t.pop_back();}
       assert(w==4);
       auto&a=list(t);if(a.empty())return false;
       auto&b=list(p);if(b.empty())return false;
       for(auto&[x,r]:a){
           auto it=b.find(sum({},x,-1));if(it==b.end())continue;
           for(auto d:targets)for(auto u:r)for(auto v:it->second){
              auto z=join(join(u,v),{d,1,0});
              if(z[2]&&(z[0]==128||!z[1]))return true;
           }
       }
       return false;
    }
};
// Recompute the short lists, then restore z,u by triangular elimination.
struct Setup{
 const Task&t;
 set<Tags> plans;
 map<Shape,set<F>> choices;
 map<Shape,vector<Row>> cleaned;

 Setup(Task&u,const LowRecord&r,const Signed&a):t(u){
    auto z=Mom(column(r,a),0).target(u.kind);
    threehalf120::Scan A(u);
    plans=A.plans(z);assert(!plans.empty());
    static map<pair<Basis,int>,Global> store;
    auto&G=store.try_emplace(make_pair(r.E,t.kind.h),r.E,t.kind.h).first->second;
    set<Tags> P;for(auto&e:plans)if(G.good(e))P.insert(e);
    plans=move(P);
    set<Shape> pick;
    for(auto&p:plans)for(auto&s:p)pick.insert(s);
    for(auto&w:u.kind.all()){
       bool live=false;
       for(auto&s:pick)if(tie(s.s,s.h,s.a,s.b,s.c)==tie(w.s,w.h,w.a,w.b,w.c)){live=true;break;}
       if(!live)continue;
       Lin L(t.z,w,t.x,t.y,t.b);
       for(auto&[s,x]:L.rows)if(pick.count(s))choices[s].insert(x);
    }
    for(auto&[s,xs]:choices){
       Full F(t,s);
       for(auto&x:xs)F.each(x);

       cleaned[s]=move(F.rows);
    }
 }
};
// Local ratios and Gamma at 2,4,8.  The three weight vectors are the
// ones in the preceding test. Take eight linear combinations modulo 64.
struct Tests {
  using Hash=uint64_t;
  static constexpr Hash mask=0x3f3f3f3f3f3f3f3fULL;

  static Hash sub(Hash a,Hash b){return(a+0x4040404040404040ULL-b)&mask;}
  Mat d[8],b[3],ib[3];
  int n;
  int w[3][8]{};
  vector<int> id;
  Tests(const Task&t,F x,F z,const Row*row):n(row?row->t.n:0){
       auto*s=row?&row->t:nullptr;auto&k=t.kind;
       Mat c=local_row(x);
       b[0]=local_row(z);
       int rB=-1,rC=-1;
       for(int g=0;g<8;g++){
           if(sign(2,g)>0||sign(k.B^k.C,g)>0)continue;
           if(sign(k.B,g)>0)rB=g;else rC=g;
       }
       assert(rB>=0&&rC>=0);
       for(int g=0;g<8;g++){
            c[g]=four120::Pair::shrink(c[g],n);
            int h=sign(1,g),a=sign(2,g),d=sign(4,g);
            int z4=0,z8=0;
            if(row){
               z4=h*row->u[0]+h*d*row->u[1];
               assert(z4%4==0);z4/=4;
               z8=8*(2*s->a*a+sign(k.B,g)*s->b+sign(k.C,g)*s->c);
            }else{
               z4=16*(1+d)+h*(16-t.b[0])+h*d*(16-t.b[1]);
               z8=16*(8*(g==0)-a-sign(k.B,g)-sign(k.C,g));
            }
            b[1][g]=Z{U(z4)};b[2][g]=Z{U(z8)};
            for(auto&r:b)r[g]=four120::Pair::shrink(r[g],n);
       }
       if(!s){
           for(int g=0;g<8;g++){
              int q=(4*((g==0)+(g==k.m))-sign(2,g));
              w[0][g]=q*(sign(2,g)+sign(k.B,g)+sign(k.C,g)-8*(g==0));
              id.push_back(g);
              w[1][g]=2*q*(sign(k.B,g)-4*((g==0)+(g==rB)));
              w[2][g]=2*q*(sign(k.C,g)-4*((g==0)+(g==rC)));
              for(auto&r:b)assert(r[g].div(2));
           }
       }else{
           id=reps({s->s,s->a,0,s->h,s->n});
           for(int g:id){
              w[1][g]=s->a*s->b*sign(2^k.B,g);w[2][g]=s->a*s->c*sign(2^k.C,g);
              w[0][g]=s->a*(s->a+(s->b*sign(2^k.B,g)+s->c*sign(2^k.C,g))/2);
           }
       }
       for(int g:id){
            Z h=c[g].inv();for(int i=0;i<3;i++)ib[i][g]=h*h.bar()*b[i][g].bar();
            d[0][g]=Z{1};
            for(int l=1;l<8;l++)d[l][g]=c[g^l]*h-Z{U(sign(l,4))};
       }
  }
  Hash hash()const{
      constexpr int num=8;
      static auto M=[](){
          array<array<U,num>,3*620> a{}; U b=6154;
          for(auto&v:a)for(auto&x:v){b=b*1664525U+1013904223U;x=b>>26;}return a;
      }();
      array<U,num> code{};
      int k=0;
      auto use=[&](Z y,bool sq){
         for(U x:{y.a,y.b,y.c,y.d}){
            const auto&v=M[k++];if(!sq)x*=2;
            if(x&63)for(int j=0;j<num;j++)code[j]+=x*v[j];
         }
      };
      for(auto&v:w){
      if(!any_of(v,v+8,[](int a){return a!=0;})){k+=620;continue;}
      for(int h=1;h<8;h++)for(int r=0;r<=h;r++){
          Z a{};
          for(int g:id)a=a+d[h][g]*d[r][g]*U(v[g]);
          use(a,h==r);
      }
      for(int m=0;m<3;m++)for(int h=0;h<8;h++){
          Z a[5]{};
          for(int g:id){
            Z p=b[m][g^h]*ib[m][g],q=p*U(v[g]);
            a[0]=a[0]+q;a[1]=a[1]+q*p;
            for(int j=0;j<3;j++)a[j+2]=a[j+2]+q*d[1<<j][g];
          }
          for(int j=0;j<5;j++)use(a[j],j==1);
      }
      }
      assert(k==3*620);
      Hash p=0;for(U x:code)p=p*256+(x&63);return p;
  }
  static Hash goal(const Task&t,const LowRecord&r,const Signed&a){
      F x=column(r,a),z{};
      for(int i=0;i<6;i++)z[i]=2*a.xy[6+i];
      z[6]=r.p[9]/2048;z[7]=32;
      return Tests(t,x,z,nullptr).hash();
  }
};
using Hash=Tests::Hash;
struct Seek{
   const Setup&S;
   struct Items{
       vector<const Row*> rows;
       map<Hash,vector<const Row*>> hashes;
       void add(Hash h,const Row&r){
           rows.push_back(&r);hashes[h].push_back(&r);
       }
   };
   using Ptr=const Items*;
   const Task&t;
   map<const Row*,Hash> cache;
   explicit Seek(const Setup&s):S(s),t(s.t){}
   bool complete(const Gram&G,Ptr*L,int m,Hash key){
      auto&v=L[0]->hashes;
      if(m==1){
          auto it=v.find(key);if(it==v.end())return false;
          for(auto*x:it->second){auto g=G;if(g.take(*x))return true;}
          return false;
      }
      for(auto&[h,d]:v){
         Hash w=Tests::sub(key,h);
         if(m==2&&!L[1]->hashes.count(w))continue;
         for(auto*x:d){auto g=G;if(g.take(*x)&&complete(g,L+1,m-1,w))return true;}
      }
      return false;
   }

   // The rows x,z,u, up to translation preserving the orientation.
   using Canon=array<int,16>;
   static Canon canon(const Row&r,const Kind&k){
       Canon m{};
       for(int g=0;g<8;g++)if((!r.t.b||sign(k.B^2,g)>0)&&(!r.t.c||sign(k.C^2,g)>0)){
          Canon a{};
          for(int i=0;i<7;i++){
             int h=sign(label[i]^2,g);
             a[i]=h*r.x[i];a[i+7]=h*r.z[i];if(i<2)a[i+14]=h*r.u[i];
          }
          m=max(m,a);
       }
       assert(m!=Canon{});
       return m;
   }
   using Match=array<Canon,2>;
   using Key=array<int,3>;
   using Result=map<Key,set<Match>>;
   Result solve(const LowRecord&r,const Signed&a){
      Result out;
      Gram q(t,r,a);
      map<Shape,Items> use;
      for(auto&[sig,R]:S.cleaned){
         auto&x=use[sig];
         for(auto&b:R){
             auto g=q;if(!g.take(b))continue;
             auto[it,fresh]=cache.try_emplace(&b);
             if(fresh)it->second=Tests(t,b.x,b.z,&b).hash();
             x.add(it->second,b);
         }
      }
      Hash goal=Tests::goal(t,r,a);
      for(auto&p:S.plans){
         Ptr L[8];int m=0;
         for(auto&s:p){
            auto&v=use.at(s);
            if(v.rows.empty())break;
            L[m++]=&v;
         }
         if(m!=(int)p.size())continue;
         sort(L,L+m,[](Ptr a,Ptr b){return a->rows.size()<b->rows.size();});
         if(!complete(q,L,m,goal))continue;
         assert(m==2&&p[0].sig()==p[1].sig());
         auto&s=p[0];
         assert(s.s==4&&s.a==1&&s.n==8&&!s.xa);
         assert((s.h==1||s.h==6||s.h==7)&&
                ((!s.b&&!s.c)||(s.b==2&&!s.c&&s.h==6)||(!s.b&&s.c==2&&s.h==7)));
         auto&ok=out[{s.h,s.b,s.c}];
         auto&Z=L[0]->hashes;
         for(auto&[h,X]:Z){
            auto it=Z.find(Tests::sub(goal,h));if(it==Z.end()||it->first<h)continue;
            for(auto*x:X)for(auto*y:it->second){
               auto g=q;if(!g.take(*x)||!g.take(*y))continue;
               Match w{canon(*x,t.kind),canon(*y,t.kind)};
               if(w[0]>w[1])swap(w[0],w[1]);
               ok.insert(w);
            }
         }
         assert(!ok.empty());
      }
      return out;
   }
};

struct Packet {
    int h,b,c;
    Seek::Match rows;
    static constexpr int width=35;
    array<unsigned char,width> encode()const{
        array<unsigned char,width>a{};
        a[0]=h;a[1]=b;a[2]=c;int p=3;
        for(auto&v:rows)for(int x:v){
           assert(-128<=x&&x<128);
           a[p++]=128+x;
        }
        assert(p==width);return a;
    }
    static vector<Packet> read(istream&f){
        int l=f.get(),u=f.get();assert(l>=0&&u>=0);
        vector<Packet> out(l+256*u);
        for(auto&p:out){
           p.h=f.get();p.b=f.get();p.c=f.get();
           for(auto&v:p.rows)for(auto&x:v)x=f.get()-128;
        }
        assert(f);return out;
    }
};

void run(const char*projections,const char*lifts,const char*out,const char*pairs){
    threehalf120::Runner A(projections,lifts);
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    vector<vector<array<unsigned char,Packet::width>>> saved(A.lifts.size());
    map<int,array<int,6>> count;
    for(auto&t:A.T){
        auto&r=A.L[t.p];
        Setup S(t,r,A.lifts[t.U[0]]);
        Seek Z(S);
        auto goal=Mom(column(r,A.lifts[t.U[0]]),0).target(t.kind);
        for(int i:t.U){
            auto&a=A.lifts[i];
            assert(goal==Mom(column(r,a),0).target(t.kind));
            auto H=Z.solve(r,a);
            auto&v=count[t.kind.h];++v[0];
            if(H.empty())continue;
            ++v[1];A.keep[i]=true;
            int h=H.begin()->first[0];++v[h==1?2:h==6?3:4];
            for(auto&[k,rows]:H){
                assert(k[0]==h);
                for(auto&u:rows){
                    for(auto&x:u){
                        assert(!x[2]&&!x[3]&&!x[4]&&!x[5]);
                        assert(abs(x[6])==8||abs(x[6])==24);
                        assert((!x[0]&&!x[1])||(h==6&&x[1]==32&&!x[0])||(h==7&&x[0]==32&&!x[1]));
                    }
                    Packet w{h,k[1],k[2],u};saved[i].push_back(w.encode());++v[5];
                }
            }
        }
    }
    for(auto&[h,v]:count){
        cout<<"Groups "<<h;for(int x:v)cout<<" "<<x;cout<<endl;
    }
    ofstream f(pairs,ios::binary);assert(f);
    for(size_t i=0;i<saved.size();i++)if(A.keep[i]){
       auto&v=saved[i];assert(v.size()<65536);
       f.put(char(v.size()%256));f.put(char(v.size()/256));
       for(auto&b:v)f.write(reinterpret_cast<const char*>(b.data()),b.size());
    }
    f.close();assert(f);A.finish(out);
}
}
#ifndef OCTMULTITHREEGRAM_INCLUDE
int main(int argc,char**argv){
 assert(argc==5);
 threegram120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
