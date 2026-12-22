// Candidate local rows and signatures on the last pair (2,3).
// C++17 with assertions. Same inputs as octmultipairresidue.
#define OCTMULTIPAIRRESIDUE_INCLUDE
#include "octmultipairresidue.cc"
namespace pairlocal120{
using namespace pairresidue120;
using pairresidue120::Grid;
using pairresidue120::Matrix;
using pairresidue120::Tag;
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

using liftpair120::Restore;using liftpair120::sub;using Obj=pair<Tag,F>;
struct Set{
   const Restore&K;
   int n;
   Matrix M;
   liftpair120::Row r;
   array<int,21> val{};
   array<int,7> lim{};
   vector<liftpair120::Row> rows;
   Set(const Restore&K,Obj p,int k,int l,const Matrix&M):K(K),n(p.first[2]),M(M){
      auto [s,m,v,a,b]=p.first;
      r.s=s;r.x=p.second;r.u[k]=32*a;r.u[l]=32*b;
      for(int j=0;j<7;j++){
          val[K.at[j]]=r.x[j];val[K.at[j+14]]=r.u[j];
          int t=K.tags[j];
          lim[j]=isqrt((t<14?M[t-7].zz:M[t-14].uu)/s);
          if(j>=2&&j!=k&&j!=l&&j!=6)assert(!M[j].uu&&!M[j].zz);
      }
      for(int i=7;i<21;i++){
          auto&d=K.A.A[i];U h=0;
          for(int j=i;j<21;j++)h+=d[j]*val[j];
          assert(!(h&(K.mod-1)));
      }
      rec(6);
   }
   bool strict(F z){
      auto v=local_row(z);
      return PS::sval(v[0])>=n+2&&PS::sval(v[4])>=n+2;
   }
   void rec(int j){
      if(j==4&&!strict(F{r.u[0],r.u[1]}))return;
      if(j<0){
         if(!strict(r.z))return;
         Matrix V=M;assert(r.ok(V));
         rows.push_back(r);return;
      }
      auto&w=K.A.A[j];U t=0;
      for(int i=j+1;i<21;i++)t-=w[i]*val[i];
      t&=K.mod-1;if(t%w[j])return;
      int step=K.mod/w[j],h=lim[j],v=K.tags[j];
      for(int p=-h+rem2(int(t/w[j])+h,step);p<=h;p+=step){
          val[j]=p;
          if(v<14){
             int b=v-7;r.z[b]=p;auto s=M[b];
             if(!sub(s,r.s,r.x[b],p,r.u[b]))continue;
          }else r.u[v-14]=p;
          rec(j-1);
      }
   }
};

struct Sections{
    Basis W;
    map<pair<int,int>,map<int,set<pair<int,int>>>> pool;
    Sections(const Basis&E):W(doubled(E)){
       int count=0;
       induction(W).each([&](F z){
          z=residue(z,16);if(!six120::C.good(z,0,true))return false;
          assert(bit(z)==1);++count;
          return false;
       });
       assert(count);
    }
    auto&load(int m,int n,int q){
       auto[it,fresh]=pool.try_emplace(make_pair(m,n));
       auto&x=it->second;
       if(fresh){
          auto R=kernel(W,m);assert(R.size()>=2);
          for(int k=0;k<n;k++)cut(R);
          auto d=power(residue(half(power(rho,4,32)),16),n/4,16);
          Slice(R,n).each([&](F z){
             z=times2(d,z,16);
             if(!invariant(z)||!six120::C.good(z,0,false))return false;
             auto p=second120::profile(z,0,false);assert(p);
             int k=signature(p->first);assert(k&&(m>>k&1));
             x[bit(z)].emplace(k,p->first);
             return false;
          });
       }
       return x[q];
    }
};
using Codes=set<pair<int,int>>;
struct Data{
   Sections Q;Negative K;
   Data(const Basis&E,const Basis&O):Q(E){K.half(O);}
   bool negative(const liftpair120::Row&y)const{
      for(auto&w:K.T.A){
         U j=0;
         for(int k=0;k<7;k++)j+=y.x[k]*w[k]+y.z[k]*w[k+7]+y.u[k]*w[k+14];
         if(j%System::m)return false;
      }
      return true;
   }
};
struct Counts{
   int tests=0,shared=0,whole=0,solo=0;
   ll restored=0;
   void inspect(const Signed&a,Tag t,const F&x,int k,bool neg,int h){
      auto [s,m,n,p,q]=t;
      assert(x[6]&&ord2(abs(x[6]))==1+n/4);
      assert(k&&(k&1)==0);
      assert(n==0||n==4||n==8||n==12);
      if(n==0)assert(k==32);
      if(p&&q){
         assert(p==q&&(p==1||p==2));
         if(p==1){assert(!neg);shared++;}
         else whole++;
         assert(abs(x[2])==abs(x[4])&&(abs(x[2])==16||x[2]==0));
         if(s==4){
            assert(m==60&&!(k&~48));
         }else{
            assert(s==8&&p==1&&m==254&&h<=32);
            if(k&12)assert(n==8||(a.pos==12804&&n==4));
         }
      }else{
         solo++;
         assert(p+q==2);
         int i=p?2:3,j=i^1,u=abs(x[p?2:4]),v=abs(x[p?4:2]);
         if(s==2){
            assert(m==((1<<i)|16)&&n>=4&&!(k&~m));
            assert(!v&&(u==0||u==32));
            if(k>>i&1)assert(n==8&&u==32);
         }else{
            assert(s==4&&(u==0||u==16)&&(v==0||v==16||v==32));
            if(u)assert(!(k&15));
            if(k>>i&1)assert(n==8);
            if(k>>j&1)assert(m==60&&n==8&&!u&&v==32);
         }
      }
      tests++;
   }
};
template<class Fn>void run(char**argv,Fn fn){
    map<int,Data> R;Counts Z;
    pairresidue120::each(argv,[&](int id,int e,const LowRecord&r,const Signed&a,const Grid&G,const Matrix&M,const Basis&E,const Basis&O,pairresidue120::Groups&u){
       auto&A=R.try_emplace(e,E,O).first->second;
       map<int,Restore>K;
       auto D=G.system(M);
       assert(M[6].xx==736);
       assert(r.p[9]==32*2048);
       for(int j=6;j<12;j++)assert(a.xy[j]==0);
       for(int j:{2,4,14,15}){
          System::Row v{};v[j]=System::m/(j<14?16:32);
          auto T=D.T;assert(!T.add(v));
       }
       for(auto c:local_row(column(r,a)))assert((c-decltype(c){1}).div(2));
       for(auto&[tag,x]:u){
          auto [s,m,n,p,q]=tag;
          int b=bit(four120::Space::cv(local_row(x)[0].divide(n/4)));
          auto&z=A.Q.load(m,n,b);if(z.empty())continue;
          auto&L=K.try_emplace(m,D,m,G.k,G.l).first->second;
          Set T(L,{tag,x},G.k,G.l,M);
          if(T.rows.empty())continue;
          Z.restored+=T.rows.size();
          bool neg=false;int h=0;
          for(auto&y:T.rows){
             h=max({abs(y.u[0]),abs(y.u[1]),h});neg|=A.negative(y);
          }
          int k=0;for(auto [i,c]:z)k|=1<<i;
          Z.inspect(a,tag,x,k,neg,h);
          fn(id,e,tag,x,b,z,T.rows,neg);
       }
    });
    cout<<"Rows "<<Z.tests<<" "<<Z.shared<<" "<<Z.whole<<" "<<Z.solo<<" "<<Z.restored<<endl;
}
}
#ifndef OCTMULTIPAIRLOCALSETS_INCLUDE
int main(int argc,char**argv){assert(argc==4);pairlocal120::run(argv,[](auto&&...){});}
#endif
