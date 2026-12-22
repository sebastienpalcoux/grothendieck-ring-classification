#pragma once
#include "octforty.hpp"
#include <fstream>
#include <sstream>

using R=Row<6>;
using K=Row<5>;
using Val=array<R,4>;
using Key=array<uint64_t,4>;
template<class T>void print(T t){for(auto x:t)cout<<x<<' ';cout<<endl;}
template<size_t n>Row<n>operator*(int c,Row<n> a){for(int& x:a)x*=c;return a;}
template<size_t n>Row<n>operator+(Row<n> a,Row<n> b){for(int i=0;i<(int)n;i++)a[i]+=b[i];return a;}
// columns R,A8,A40,A20,A40p, q
constexpr R digits[2][4]={
    {{4,0,0,0,0,4},{0,1,1,0,2,0},{0,0,0,4,0,0},{0,-1,-1,0,2,0}},
    {{-4,0,0,0,0,4},{0,1,-1,0,0,0},{0},{0,-1,1,0,0,0}}
};
int dot(R a,K k,int q){
    int n=a[5]*q;
    for(int i=0;i<5;i++)n+=a[i]*k[i];
    return n;
}
Val evalK(F a){
    Val V{};
    for(int l=0;l<2;l++){
        auto term=[&](int c,int idx){
            int i=rem2(3*idx,8);
            if(i>=4)c=-c;
            int r=((l?4:2)*idx%5+5)%5;
            R t=c*digits[l][i%4];
            if(!r){for(R& v:V)v=v+(-1)*t;}
            else V[r-1]=V[r-1]+t;
        };
        term(a[0],0);
        for(int j=1;j<8;j++){
            int b=indexK[j];
            term(a[j],b);term(a[j],-b);
        }
    }
    return V;
}
struct Table {
    int q,j;
    Rows<6> rows,squares;
    Table(int q,int j,Basis B):q(q),j(j){
        for(F b:B)for(int g=0;g<8;g++){
            F a=act(g,b);
            for(auto row:evalK(a))rows.push_back(row);
            for(auto row:evalK(residue(act(3,mul(a,a,16*q)),16*q)))squares.push_back(row);
        }
    }
    bool key(Key& k,const Rows<6>& M,K t)const{
        k={};
        for(int n=0;n<256;n++){
            auto r=M[n];int v=rem2(dot(r,t,q),16*q);
            if(v%(8*q))return false;
            if(v)k[n/64]|=1ull<<(n%64);
        }
        return true;
    }
    map<Key,vector<K>> list(bool B){
        map<Key,vector<K>> out;
        int m=16*q;
        auto M=rows;
        for(auto& r:M)r=2*r;
        for(auto& l:digits)for(R a:l)M.push_back((B?q:2*q)*a);
        if(!B){
            for(int l=0;l<2;l++){
                auto a=digits[l];
                R constj={0,0,0,0,0,-8};
                R sum=a[0]+a[1]+a[2]+a[3];
                M.push_back(q*sum+(j?0:1)*constj);
                if(j){
                    M.push_back(q*(a[1]+a[3]));
                    M.push_back(q*(a[2]+a[3])+constj);
                }
            }
        }
        auto E=echelon(M,m);
        K t{};
        R r0=E[5];
        if(dot(r0,t,q)%m)return out;
        auto visit=[&](auto&& self,int i)->void{
          if(i<0){
              Key k;
              if(!key(k,B?rows:squares,t))return;
              out[k].push_back(t);
              return;
          }
          int h=B?2*q:q;
          int lo=i?-h:B?-q:-q/2;
          int hi=i?h:B?q:q-1;
          R a=E[i];int d=a[i];t[i]=0;
          int v=rem2(-dot(a,t,q),m);
          if(v%d)return;
          for(int z=lo+rem2(v/d-lo,m/d);z<=hi;z+=m/d){
              t[i]=z;self(self,i-1);
          }
          t[i]=0;
        };
        visit(visit,4);
        return out;
    }
};
struct Pair{
    K c,b;
    bool good(int q) const{
        int r=c[0],v=b[0];
        if(2*max({r,-2*r,v})>v+q)return false;
        for(int i=1;i<5;i++)if(2*abs(c[i])+abs(b[i])>2*q)return false;
        return true;
    }
    K C()const{K t=c;for(int i:{2,3,4})t[i]=abs(t[i]);return t;}
    K B()const{K t=b;for(int i:{2,3,4})t[i]=abs(t[i]);return t;}
};
using Group=pair<K,K>;
map<Group,vector<Pair>> pairs(int q,int j,Basis B){
    Table t(q,j,B);
    auto C=t.list(false),D=t.list(true);
    map<Group,vector<Pair>> out;
    for(auto& [k,Cs]:C)if(D.count(k))for(auto c:Cs)for(auto b:D.at(k)){
        Pair P{c,b};if(!P.good(q))continue;
        out[{P.C(),P.B()}].push_back(P);
    }
    return out;
}

using GramRow=Row<12>;
constexpr int Q=1024;
constexpr int GM=1<<24;
int weight(int i,int g){
    int a=g%4,b=g/4,u=a%2?-1:1,w=b?-1:1,r=a%2?0:a?(-2):2;
    return array<int,6>{1,u,w,u*w,r,r*w}[i];
}
ll inner(F a,F b){
    ll z=0;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++)z+=ll(a[i])*b[j]*tr(table[i][j]);
    return z;
}
struct Gram {
    Rows<12> H;
    explicit Gram(const Basis& T){
        Rows<12> W;
        for(F a:T)for(int u=0;u<2;u++){
            F c=u?(-1)*act(3,prod(a,a)):2*a,b=u?a:F{};
            array<F,6> C{},B{};
            for(int i=0;i<6;i++)for(int g=0;g<8;g++){
                C[i]=C[i]+weight(i,g)*act(g,c);
                B[i]=B[i]+weight(i,g)*act(g,b);
            }
            for(F z:T)for(int g=0;g<8;g++)for(int v=0;v<2;v++){
                F w=act(g,z);
                F e=v?(-1)*act(3,prod(w,w)):2*w,f=v?w:F{};
                GramRow row{};
                for(int i=0;i<6;i++){
                    ll a0=inner(C[i],e),a1=inner(B[i],f);
                    ll a2=inner(C[i],f)+inner(B[i],e);
                    if(i==0)row[11]=rem2(16*(a0+a1+a2),GM);
                    if(i==1){
                        row[0]=rem2(8*a0+32*a1,GM);
                        row[9]=rem2(8*a0+16*a2,GM);
                        row[10]=rem2(-16*a1,GM);
                    }
                    if(i>=2){
                        int m=i==4?4:2;
                        row[2*i-3]=rem2(m*a0,GM);
                        row[2*i-2]=rem2(4*m*a1,GM);
                    }
                }
                W.push_back(row);
            }
        }
        for(int i=9;i<12;i++){
            GramRow row{};row[i]=128*Q;W.push_back(row);
        }
        H=echelon(W,GM);
        // Certify 128 Q times the full lattice by successive lifting.
        for(int i=0;i<12;i++){
            GramRow r{};r[i]=128*Q;
            for(int h=i;h<12;h++){
                assert(r[h]%H[h][h]==0);
                int v=r[h]/H[h][h];
                for(int l=h;l<12;l++)r[l]=rem2(r[l]-ll(v)*H[h][l],GM);
            }
        }
    }
};
using M=GramRow;
using X=std::array<ll,12>;
using Ms=M;
// Integer lower bounds to within 1/100000 of each weight.
constexpr ll scale=100000;
ll lower(int y,int b,int d){
    // lower bound for scale*y/(b*sqrt(d))
    if(!y)return 0;
    ll s=scale*y;
    assert(b>0&&d>0&&abs(y)<1000);
    ll a=isqrt(s*s/(d*b*b));
    return y>0?a:-a-1;
}
ll negsqrt(int y,int d){
    // lower bound for -2*scale*sqrt(y/d)
    return -isqrt(4*scale*scale*y/d)-1;
}
struct Weights{
    X m{};
    ll b{},c{};
    Weights(int x,int y,int z){
       // All weighted sums are multiplied by 42; components nonnegative.
       auto p=[&](int h){
          int t=h*x-2*y;
          return lower(-max(abs(3*t-3*h*z),abs(t+3*h*z)),6,5);
       };
       auto r=p(2),s=p(-1),u=lower(-y,1,5);
       m[0]=14*(r+2*s+3*u);
       m[9]=28*(r-s);
       m[10]=-42*u;
       m[11]=scale*(42*x+42*y-6*z);
       int a=min({30*(x-z),-10*x-30*z,15*z,-6*(x-z)}),
           h=max({30*(x-z),-10*x-30*z,15*z,2*x+6*z});
       auto lo=lower(a,30,8),hi=lower(-h,30,8);
       m[1]=21*(lo+hi); b=21*(lo-hi);
       lo=lower(-2*y,3,8);hi=lower(-2*y,1,8);
       m[2]=21*(lo+hi); c=21*(lo-hi);
       m[3]=42*lower(-x-z,1,40);
       m[4]=42*lower(-2*y,1,40);
       m[5]=42*negsqrt(x*x+z*z,20);
       m[6]=42*lower(-4*y,1,20);
       m[7]=42*negsqrt(x*x+z*z,40);
       m[8]=42*lower(-4*y,1,40);
    }
    ll basis(Group g,int q)const {
        return (2*b*g.first[1]+c*g.second[1])*Q/(2*q);
    }
};
vector<Weights> W;
void scan(){
    for(auto [x,y,z]:{tuple<int,int,int>{2,1,0},{1,0,0},{2,1,1},{3,1,0},{3,1,1},{3,2,1},{4,2,1},{4,2,2},{6,3,2},{4,1,1},{4,3,0},{1,1,0},{2,3,1},{3,2,0},{3,0,1},{2,1,2},{4,1,2},{4,3,2},{2,2,1},{5,2,1},{0,1,0},{6,2,1}})W.emplace_back(x,y,z);
}
struct Stats {
    ll cnt=0,types=0,init=0,masses=0,signedm=0;
    map<int,int> z;
    array<ll,12>steps{};
};
struct Masses {
    int q;
    Group g;
    const Rows<12>& H;
    Stats& S;
    M L{},U{},a{};
    vector<M> out;
    vector<X> mincut;
    Masses(int q,Group g,const Rows<12>& H,Stats& s):q(q),g(g),H(H),S(s){
        L[9]=U[9]=g.first[0]*Q/q;
        L[10]=U[10]=g.second[0]*Q/q;
        L[11]=U[11]=Q;
        L[0]=max({L[9],-2*L[9],L[10]});U[0]=(Q+L[10])/2;
        for(int i=1;i<5;i++){
            L[2*i-1]=abs(g.first[i])*Q/q;
            L[2*i]=abs(g.second[i])*Q/(2*q);
            U[2*i-1]=Q-L[2*i];U[2*i]=Q-L[2*i-1];
        }
        for(const auto& w:W){
           X c{};c[11]=w.basis(g,q);
           for(int i=0;i<12;i++){
                c[11]+=w.m[i]*L[i];
                if(i<9)c[i]=w.m[i];
           }
           c[11]+=min(ll(0),c[0])*(U[0]-L[0]);
           for(int i=1;i<9;i+=2)c[11]+=min({ll(0),c[i],c[i+1]})*(U[i]-L[i]);
           if(c[11]>1)return;
           mincut.push_back(c);
        }
        S.init++;
        visit(11);
    }
    void visit(int i){
       if(i<0){

          for(const auto& w:W){
              ll t=w.basis(g,q)+inner_product(w.m.begin(),w.m.end(),a.begin(),0ll);
              if(t>1)return;

          }

          S.masses++;
          out.push_back(a);return;
       }
       int m=128*Q;
       int d=min(m,H[i][i]);
       ll h=0;for(int j=i+1;j<12;j++)h-=ll(H[i][j])*a[j];
       if(h%d)return;
       int step=m/d;
       int high=(i<9&&i%2)?Q-a[i+1]:U[i];
       for(int v=high-rem2(high-h/d,step);v>=L[i];v-=step){
           S.steps[i]++;
           if(i>0&&i<9&&i%2&& (v-a[i+1])%(Q/q*(i==5?2:1)))continue;
           a[i]=v;
           if(i>0&&i<9&&i%2){
              bool bad=false;
              for(const auto& c:mincut){
                 ll t=c[11];
                 for(int j=i;j<9;j+=2)t+=c[j]*(a[j]-L[j])+c[j+1]*(a[j+1]-L[j+1])-min({ll(0),c[j],c[j+1]})*(U[j]-L[j]);
                 if(t>1){bad=true;break;}
              }
              if(bad)continue;
           }
           visit(i-1);
       }
    }
};

// R4 and R8, new coordinates scaled by q. Unknowns
// N0..N4; V0,V3,U0..4,M0,1,2,4 ; d1,d2,d3,d4; C0..4 B0..4 q.
// d3 = 2 q delta3, other d_i = 4 q delta_i
constexpr int nvar=31,nun=16,nd=20;
using Hr=Row<nvar>;
using Assign=array<int,16>;
struct Parity {
  int q,mod;
  Rows<nvar> H;
  Parity(int q,const Basis& A):q(q),mod(64*q){
    Rows<nvar> W;
    for(F a:A)for(int g=0;g<8;g++){
       F x=residue(act(g,a),mod);
       Val L[4];
       for(int i=0;i<4;i++){
          L[i]=evalK(x);x=residue(act(3,mul(x,x,mod)),mod);
       }
       for(int h=0;h<4;h++){
          add(W,0,4,L[0][h],0);
          add(W,0,-2,L[2][h],4);add(W,0,-2,L[1][h],5);finish(W);
          add(W,0,4,L[0][h],1);
          add(W,0,-2,L[2][h],4);add(W,0,2,L[1][h],5);finish(W);
          for(int l:{2,3}){
             add(W,0,4,L[0][h],l);
             add(W,0,-1,L[3][h],4);add(W,0,1,L[2][h],5);add(W,0,l==2?-2:2,L[1][h],1);finish(W);
          }
       }
    }
    for(int l=0;l<4;l++)for(auto& h:digits)for(auto d:h){add(W,0,mod/16,d,l);finish(W);}
    H=echelon(W,mod);
  }
  Hr z{};
  void add(Rows<nvar>&,int,int f,R a,int l){
     for(int i=0;i<5;i++){
        int w=f*a[i];
        if(l==0)z[i]+=w;
        if(l==1)z[i==3?18:i==4?15:12+i]+=w;
        if(l==2)z[7+i]+=w;
        if(l==3){
           if(i==0||i==3)z[i?6:5]+=w;
           else {if(i==4)w=-w;z[7+i]+=w;z[15+i]-=w;}
        }
        if(l==4||l==5)z[20+(l-4)*5+i]+=w;
     }
     if(!l||l>=4)z[30]+=f*a[5];
  }
  void finish(Rows<nvar>& W){W.push_back(z);z={};}
};
struct Signed {
  const Parity& O;
  int mod,q,d;
  Pair p;
  Hr rhs{};
  bool ok=true;
  Signed(const Parity& O,Pair p):O(O),mod(O.mod),q(O.q),d(Q/q),p(p){
     for(int i=0;i<31;i++){
        auto& a=O.H[i];
        int v=q*a[30];
        for(int j=0;j<5;j++)v+=p.c[j]*a[20+j]+p.b[j]*a[25+j];
        rhs[i]=rem2(v,mod);
        if(i>=20&&rhs[i])ok=false;
     }
  }
  struct Test {
    const Signed& S;
    const M& a;
    Assign b{},L{},U{};
    Hr pre{};
    K ct{},r{};
    int step=0;
    std::function<bool()> accept=[](){return true;};
    Test(const Signed& s,const M& a):S(s),a(a){}
    int down(int m){return m>=0?m/S.d:-((-m+S.d-1)/S.d);}
    int up(int m){return -down(-m);}
    int run(){
       const auto& H=S.O.H;int d=S.d;
       K h{};
       for(int i=1;i<5;i++){
         int u=a[2*i-1],v=a[2*i];
         ct[i]=2*(u-v);
         assert(ct[i]%d==0);h[i]=(i==3?1:2)*ct[i]/d;
         r[i]=2*(Q-u-v);
       }
       for(int i=19;i>=0;i--){
          const auto& t=H[i];
          int v=S.rhs[i]+t[16]*h[1]+t[17]*h[2]+t[18]*h[3]+t[19]*h[4];
          if(i>=16&&v%S.mod)return 0;
          pre[i]=v;
       }
       int e=Q-2*a[0]+a[10];r[0]=e;
       L[0]=up(Q-2*e);U[0]=down(Q-e);
       for(int i:{1,2,3,4})L[i]=-(U[i]=down(r[i]));
       for(int i:{0,1,2,4}){
          int j=i==4?15:12+i;
          L[j]=-(U[j]=down(r[i]));
       }
       for(int i=0;i<=4;i++){
          int m=(i==0||i==3)?0:ct[i];
          L[7+i]=up(m-r[i]);U[7+i]=down(m+r[i]);
       }
       return rec(15)?4:step;
    }
    bool rec(int i){
       int d=S.d;
       if(i==6){
          for(int k:{0,3})L[k==3?6:5]=-(U[k==3?6:5]=down(r[k])-abs(b[7+k]));
       }
       if(i==4){
          step=max(step,2);
          L[0]=up(Q-2*r[0])+abs(b[5])+abs(b[7])+abs(b[12]);
          L[3]=-(U[3]=down(r[3])-abs(b[6])-abs(b[10]));
          for(int k:{1,2,4}){
             int c=b[7+k]*d-ct[k],m=d*b[k==4?15:12+k];
             L[k]=up(-r[k]+abs(m+c));
             U[k]=down(r[k]-abs(m-c));
          }
       }
       if(i<0)return accept();
       auto& t=S.O.H[i];int w=pre[i];
       for(int k=i+1;k<16;k++)w+=t[k]*b[k];
       int h=t[i];
       if(w%h)return false;
       int g=S.mod/h;
       for(int v=L[i]+rem2(-w/h-L[i],g);v<=U[i];v+=g){
           b[i]=v;if(i==12)step=max(step,1);
           if(rec(i-1))return true;
       }
       return false;
    }
  };
};
template<class T>void put(ostream& f,const T& t){for(auto x:t)f<<x<<' ';}

struct Even{
  int mod,q;
  Rows<21> H[3];
  Even(int q,const Basis& A):mod(64*q),q(q){
     for(int s=0;s<3;s++){
        int m=s==2?2*mod:mod;
        Rows<21>W;
        for(F a:A)for(int g=0;g<(s==2?1:8);g++){
           F x=residue(act(g,a),m);
           Val T[5];
           for(int i=0;i<=4;i++){T[i]=evalK(x);x=residue(act(3,mul(x,x,m)),m);}
           for(int l=0;l<4;l++){
              Row<21>r{};
              int v=s==2?1:0;
              for(int i=0;i<6;i++){
                 int f[4]={4,s==0?-2:2,s==2?-1:1,1};
                 for(int k=0;k<4;k++){
                   if(i==5 && ((k==0&&s!=0)||(k==1&&s==2)))continue;
                   r[i==5?20:5*k+i]+=(s==2?f[k]:k>=2?-1:f[k])*T[k+v][l][i];
                 }
              }
              W.push_back(r);
           }
        }
        if(s!=2)for(auto& h:digits)for(auto e:h){
           Row<21> r{};
           for(int i=0;i<5;i++)r[i]=e[i]*m/16;
           if(!s)r[20]=e[5]*m/16;
           W.push_back(r);
        }
        H[s]=echelon(W,m);
     }
  }
  struct Check {
    const Even& E;const Signed::Test& T;
    int q,d;Pair p;
    Row<21> x{};
    K z[2]{},a[2]{},b[2]{};
    std::function<bool()> accept=[](){return true;};
    Check(const Even& E,const Signed::Test& T):E(E),T(T),q(E.q),d(T.S.d),p(T.S.p){
      for(int i=0;i<5;i++){x[i+10]=p.b[i];x[i+15]=p.c[i];}x[20]=q;
    }
    bool test(){
      auto& w=T.b;
      auto& r=T.r;
      bool full=true;for(int v:r)if(v)full=false;
      if(full){
         for(int l:{1,3,5,7}){
            for(int k=0;k<5;k++){
               int h=w[k+7];
               if(l%4==3){
                  if(!k||k==3)h=w[k?6:5];
                  else h=(k==4?-1:1)*(h-2*T.ct[k]/d);
               }
               x[k]=l<4?h:-h;
               x[k+5]=(l%4==1?1:-1)*(k==3?T.ct[3]/d:w[k==4?15:12+k]);
            }
            for(const auto& t:E.H[2])if(inner_product(t.begin(),t.end(),x.begin(),0ll)%(2*E.mod))return false;
         }
      }
      for(int k=0;k<5;k++)x[k+5]=w[k];
      for(int k:{1,2,4}){
         int u=w[7+k]*d-T.ct[k],n=w[k]*d,m=w[k==4?15:12+k]*d;
         int l=min(n-abs(m+u),-n-abs(m-u));
         int lim=(r[k]+l)/d;
         assert(lim>=0);
         for(int i=0;i<2;i++)a[i][k]=-(b[i][k]=lim);
      }
      int jm=2*Q-r[3];
      // H0 = 2u - N0 - m4 ; m4>=abs M. D5 total m4+m5+|U|+|V| <= 1-2u+N
      a[0][0]=Tup(4*(Q-r[0])-Q)-2*w[0]+abs(w[7])+abs(w[5]);
      b[0][0]=Tdown(2*(Q-r[0]))-w[0]-abs(w[12]);
      a[1][3]=Tup(2*jm-2*Q)+abs(w[10])+abs(w[6]);
      b[1][3]=Tdown(jm)-abs(w[3]);
      return rec(0,20);
    }
    int Tup(int n)const{return -Tdown(-n);}
    int Tdown(int n)const{return n>=0?n/d:-((-n+d-1)/d);}
    bool rec(int s,int i){
       const auto& t=E.H[s][i];
       int w=inner_product(t.begin()+max(5,i+1),t.end(),x.begin()+max(5,i+1),0);
       if(i>=5){
          w+=t[i]*x[i];
          if(w%E.mod)return false;
          return rec(s,i-1);
       }
       for(int k=i+1;k<5;k++)w+=t[k]*z[s][k];
       int h=t[i];if(w%h)return false;
       int g=E.mod/h;
       for(int v=a[s][i]+rem2(-w/h-a[s][i],g);v<=b[s][i];v+=g){
          z[s][i]=v;
          if(i){if(rec(s,i-1))return true;}
          else if(s){if(accept())return true;}
          else {
             auto& b0=T.b;
             int zeta=Q-4*(Q-T.r[0])+2*b0[0]*d+z[0][0]*d-(abs(b0[7])+abs(b0[5]))*d;
             a[1][0]=-(b[1][0]=Tdown(zeta));
             int jm=2*Q-T.r[3];
             // H3 ≤ 2m5, so bound H3 starting at jmin
             int jmin=2*jm-2*Q+(abs(b0[10])+abs(b0[6])+abs(z[0][3]))*d;
             a[1][3]=Tup(jmin);
             if(rec(1,20))return true;
          }
       }
       return false;
    }
    bool run(){
       a[0][3]=-(b[0][3]=Tdown(T.r[3])-abs(T.b[3])-abs(T.b[10])-abs(T.b[6]));
       return test();
    }
  };
};


using root=Row<4>;
using fr=array<root,8>;
constexpr int Mloc=1<<16;
root zi={1};
root shift(root a,int k){
  root b;
  for(int i=0;i<4;i++){int u=rem2(i+k,8);b[u%4]=u<4?a[i]:-a[i];}
  return b;
}
root conj(root a){return {a[0],-a[3],-a[2],-a[1]};}
root odd(root a,int t){
   root b{};
   for(int i=0;i<4;i++){int u=rem2(i*t,8);b[u%4]=u<4?a[i]:-a[i];}
   return b;
}
root operator+(root a,root b){for(int i=0;i<4;i++)a[i]+=b[i];return a;}
root operator-(root a,root b){for(int i=0;i<4;i++)a[i]-=b[i];return a;}
root operator*(int s,root b){for(auto& x:b)x*=s;return b;}
root operator*(root a,root b){
   root c{};
   for(int i=0;i<4;i++)for(int j=0;j<4;j++)c[(i+j)%4]+=rem2(ll(a[i])*b[j]*(i+j<4?1:-1),Mloc);
   for(auto& t:c)t=rem2(t,Mloc);
   return c;
}
bool div(root z,int q){for(int t:z)if(t%q)return false;return true;}
bool integral(fr c,int q){for(auto z:c)if(!div(z,q))return false;return true;}
root inv(root a){
   root b=zi;
   for(int i=0;i<6;i++)b=b*(2*zi-a*b);
   assert(a*b==zi);return b;
}
fr transform(fr c,int j){
   fr d{};
   root pi={0,1,0,-1};
   for(int i=0;i<8;i++){
       auto a=c[i];
       if(j){
          a=shift(a,1)-shift(a,3);assert(div(a,2));
          for(int& t:a)t/=2;
       }
       d[i]=a;
   }
   return d;
}
fr row(K k,int q){
   fr c{};
   for(int g=0;g<8;g++){
      root a{};
      for(int i=0;i<4;i++){
         int u=dot(digits[g%2][i],k,q);
         assert(u%8==0);a[i]=u/8;
      }
      c[g]=odd(a,(g&2?-1:1)*(g&4?5:1));
   }
   return c;
}
vector<F> bases[64];
void initbasis(){
 for(int m=1;m<64;m+=2){
    set<int>S={0};
    int n=__builtin_popcount(m)+__builtin_popcount(m&48);
    for(int l=1;l<6561;l++){
        int t=l;F v{};int mask=0;
        for(int i=0;i<8;i++){int d=t%3;v[i]=d==2?-1:d;if(d)mask|=1<<i;t/=3;}
        if(S.count(mask))continue;
        bool ok=true;
        for(int h=0;h<6;h++)if(!(m>>h&1)){
           int a=0,b=0;
           for(int i=0;i<8;i++){a+=weight(h,i)*v[i];b+=weight(h,plusG(i,1))*v[i];}
           if(a||b)ok=false;
        }
        if(!ok)continue;
        bases[m].push_back(v);
        auto R=S;for(int u:R)S.insert(mask^u);
        if(int(bases[m].size())==n)break;
    }
    assert(int(bases[m].size())==n);
 }
}
struct Rot{
   fr c;
   int mask=0;
   int h;
   Rot(fr c,int h):c(c),h(h){
      for(int d=0;d<6;d++){
         root v{};for(int g=0;g<8;g++)v=v+weight(d,g)*c[g];
         int f=h*(d<4?1:2);ll z=0;
         for(int k:v)z+=ll(k)*k;
         if(z==ll(f)*f)mask|=1<<d;
      }
      assert(mask&1);
   }
   fr image(const F& v)const{
      fr w{};for(int i=0;i<8;i++)if(v[i])for(int j=0;j<8;j++)
         w[j]=w[j]+v[i]*c[plusG(j,negG(i))];
      return w;
   }
   fr insert(fr w,const fr& b)const{
      fr y{};
      for(int g=0;g<8;g++){
         auto x=w[g]*b[g];
         if(x!=root{})for(int j=0;j<8;j++)y[j]=y[j]+x*conj(c[plusG(g,negG(j))]);
      }
      return y;
   }
};
struct Local {
  int q,j,h;
  array<Rot,4>T;
  K c,b,N,M0,U,V,H,J;
  void fill(K c,K b,Ms a,Row<16> r,K H,K J){
     this->c=c;this->b=b;this->H=H;this->J=J;
     for(int k=0;k<5;k++){
         int d=k?2*q*(a[2*k-1]-a[2*k])/1024:0;
         N[k]=r[k];
         M0[k]=k==3?d:r[k==4?15:12+k];
         U[k]=r[7+k];V[k]=k==0?r[5]:k==3?r[6]:(k==4?-1:1)*(U[k]-2*d);
     }
     auto add=[&](fr u,fr v,int k){for(int i=0;i<8;i++)u[i]=u[i]+shift(v[i],k);return u;};
     T[0]=Rot(row(c,q),h);T[1]=Rot(row(b,q),h);
     T[2]=Rot(add(row(N,q),row(M0,0),2),h);
     T[3]=Rot(add(add(add(row(H,q),row(U,0),1),row(J,0),2),row(V,0),3),h);
  }
  Local(int q,int j):q(q),j(j),h(4*q),T{{Rot(row(K{},q),h),Rot(row(K{},q),h),Rot(row(K{},q),h),Rot(row(K{},q),h)}}{}
  int tests(fr b)const{
     fr sq=b;for(auto& a:sq)a=a*a;
     for(int r=3;r>=1;r--){
        if(T[r].mask==1)continue;
        for(auto& v:bases[T[r].mask]){
            auto z=T[r].insert(T[r].image(v),b);
            if(!integral(z,h*h))return r;
        }
        int mask=T[r].mask&T[r-1].mask;
        if(mask==1)continue;
        for(auto& v:bases[mask]){
            auto z=T[r].insert(T[r].image(v),b);
            auto y=T[r-1].insert(T[r-1].image(v),sq);
            for(int g=0;g<8;g++){
                auto a=z[g]-y[g];
                if(r==1&&!div(a,2*h*h))return r+3;
                if(!div(a,h*h)||accumulate(a.begin(),a.end(),0)%(2*h*h))return r+3;
            }
        }
     }
     return 0;
  }
  int run(){
     auto d=transform(T[0].c,j);fr f=d;
     for(auto& a:f)a=inv(a);
     for(int k:{1,2,4,3,5,6,7}){
        fr b{};
        for(int i=0;i<8;i++)b[i]=d[plusG(k,i)]*f[i];
        int s=tests(b);if(s)return s;
     }
     return 0;
  }
};
template<class T>void get(istream& in,T& a){for(auto& t:a)in>>t;}
bool generates(const M& a){
    return (a[6]&&(a[2]||a[4]||a[8])) || (a[8]&&(a[2]||a[4]));
}
