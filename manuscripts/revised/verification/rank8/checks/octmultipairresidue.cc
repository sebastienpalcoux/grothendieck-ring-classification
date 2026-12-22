// Pair (2,3) at r=-7/16. Check the common local residues.
// Input: split catalog, signed records and flags of octmultipairhigh.
// C++17 with assertions.
#define OCTMULTIPAIRWEAK_INCLUDE
#include "octmultipairweak.cc"
namespace pairresidue120{
using namespace pairwhole120;
using Grid=saturate120::Grid;
using pairwhole120::M;using pairwhole120::R;
using Project=pairwhole120::Project;
using Matrix=saturate120::Matrix;
using Moment=pairwhole120::Moment;
using Tag=pairwhole120::Tag;
using Key=pairwhole120::Key;
using namespace twoshift120;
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

using Group=pair<Tag,F>;
using Groups=vector<Group>;
using Test=array<unsigned,24>;
struct Row{
   Test t{};
   F sq{};
   int c,d,u,v;
   bool half;
   void push(Mat C,int m,int n,int s,int a,int b,const F&x){
       auto q=repr(m,a?2:3);
       assert(int(q.size())==s&&n%4==0);
       for(auto&z:C)z=z.divide(n/4);
       c=s*a*a;d=s*b*b;u=s*a*x[2];v=s*b*x[4];half=(a&1);
       for(int k=0;k<7;k++)sq[k]=s*x[k]*x[k];
       for(int g:q){
          auto w=C[g].inv();
          int j=(a+b*sign(1,g))/2,k=(a-b*sign(1,g))/2;
          int p=0;
          for(int h:{1,2,4}){
              auto z=C[g^h]*w-Z{U(sign(4,h))};
              for(auto y:{z.a,z.b,z.c,z.d}){
                 t[p++]+=y*U(j*j);t[p++]+=y*U(j*k);
              }
          }
       }
   }
};
struct Search{
   vector<Row> R;
   Matrix G;
   int completed=0;
   Search(Matrix G):G(G){}
   void rec(int i,Row q){
     if(q.c==32&&q.d==32){
        if(!q.half||q.u||q.v)return;
        ++completed;
        for(U x:q.t)if(x&63)return;
        assert(false);
     }
     for(;i<int(R.size());i++){
        auto&b=R[i];
        if(q.c+b.c>32||q.d+b.d>32)continue;
        auto z=q;
        bool ok=true;
        for(int k=0;k<7;k++)if((z.sq[k]+=b.sq[k])>G[k].xx){ok=false;break;}
        if(!ok)continue;
        z.c+=b.c;z.d+=b.d;z.u+=b.u;z.v+=b.v;z.half|=b.half;
        for(int k=0;k<24;k++)z.t[k]+=b.t[k];
        rec(i,z);
     }
   }
};
// Common residues of the even coordinates modulo four and of
// the sum of the odd coordinates. The chosen shift is chi_4(h).
int parity(Mat C,int n,bool both){
    for(auto&w:C)w=w.divide(n/4);
    int k=0;
    for(int h=1;h<8;h++){
       auto t=C[h]*C[0].inv()-Z{U(sign(4,h))};
       for(int g=1;g<8;g++)if(both||!(g&1)){
          auto p=t-(C[h^g]*C[g].inv()-Z{U(sign(4,h))});
          if((p.a|p.c|(p.b+p.d))&3)return -1;
       }
       k=k*8+int((t.a&2)/2+(t.c&2)+2*((t.b+t.d)&2));
    }
    return k;
}
struct Stats{
   int all=0,same=0,main=0,tables=0,lists=0;
};
Groups collect(const Grid&G,const Matrix&M,const F&I,Stats&z){
   assert(G.i==2&&G.j==3);
   auto A=local_row(I);
   for(int g=0;g<8;g++){
      assert(!PS::sval(A[g]));
      for(int h=1;h<8;h++)assert(PS::sval(A[g^h]-A[g]*U(sign(4,h)))>=8);
   }
   for(int h=1;h<8;h++){
      Z u{};
      for(int g:{0,2,4,6})u=u+(A[g^h]*A[g].inv()-Z{U(sign(4,h))});
      assert(u.div(16));
   }
   map<int,Search> bins;Groups pending;
   HProject P(G,M);
   P.each([&](F x,Mat C,int n,int m,int s,int a,int b){
      if((a%2==0&&s*a*a==32)||(b%2==0&&s*b*b==32))return false;
      for(int g:repr(m,a?2:3))if(!b||!a||sign(1,g)>0){
         for(int k=0;k<7;k++)if(x[k]&&sign(label[k]^(a?2:3),g)<0){
            if(x[k]>0)return false;
            break;
         }
      }
      if(PS::sval(C[0]-C[2])<n+6)return false;
      assert(n%4==0);++z.all;
      int l=parity(C,n,!a||!b||a!=b);if(l<0)return false;
      ++z.same;
      if(!l){
         pending.emplace_back(Tag{s,m,n,a,b},x);
         ++z.main;return false;
      }
      auto&B=bins.try_emplace(l,M).first->second;
      B.R.emplace_back().push(C,m,n,s,a,b,x);
      return false;
   });
   for(auto&[k,B]:bins){
      ++z.tables;
      B.rec(0,Row{});z.lists+=B.completed;
   }
   return pending;
}
template<class Fn>void each(char**argv,Fn fn){
   pairsieve120::init();auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
   ifstream f(argv[2],ios::binary),bits(argv[3],ios::binary);assert(f&&bits);
   Signed a;Clip c;Stats z;int id=0,n=0;
   while(a.read(f)){
      assert(bits.get()==64);++n;
      auto&r=L.at(a.pos-1);
      if(pairhigh120::strong(r))continue;
      int e=c.tighten(r,a,other_label(3));
      Grid G(3,r,O.at(r.id),c.E[e]);auto M=matrix(r,a);
      auto u=collect(G,M,column(r,a),z);
      fn(++id,e,r,a,G,M,c.E[e],O.at(r.id),u);
   }
   assert(id==108&&n==144&&f.eof()&&bits.get()==-1);
   cout<<"Residues "<<z.all<<" "<<z.same<<" "<<z.main<<" "<<z.tables<<" "<<z.lists<<endl;
}
}
#ifndef OCTMULTIPAIRRESIDUE_INCLUDE
int main(int argc,char**argv){assert(argc==4);pairresidue120::each(argv,[](auto&&...){});}
#endif
