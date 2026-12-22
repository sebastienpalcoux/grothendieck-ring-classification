// C++17, assertions enabled. Half pairs at q=64 in conductor 120.
// Run next to octmultispectral.txt.
#define OCTMULTISPECTRAL_INCLUDE
#include "octmultispectral.cc"
namespace pairs120{
using namespace spec120;
// Power basis of Z[zeta_8], reduced modulo 2^32 before divisions.
using U=uint32_t;
struct Z4{
 U a,b,c,d;
 Z4 operator+(Z4 y)const{return {a+y.a,b+y.b,c+y.c,d+y.d};}
 Z4 operator-(Z4 y)const{return {a-y.a,b-y.b,c-y.c,d-y.d};}
 Z4 operator*(U m)const{return {m*a,m*b,m*c,m*d};}
 Z4 operator*(Z4 y)const{return {
   a*y.a-b*y.d-c*y.c-d*y.b,
   a*y.b+b*y.a-c*y.d-d*y.c,
   a*y.c+b*y.b+c*y.a-d*y.d,
   a*y.d+b*y.c+c*y.b+d*y.a};}
 Z4 bar()const{return {a,-d,-c,-b};}
 Z4 shift(int g)const{auto z=g&1?bar():*this;return g&2?Z4{z.a,-z.b,z.c,-z.d}:z;}
 U any()const{return a|b|c|d;}
 bool div(U m)const{return !(any()&(m-1));}
 Z4 divide(int k)const{assert(div(1<<k));return {a>>k,b>>k,c>>k,d>>k};}
 Z4 strip()const{return (*this*Z4{1,0,U(-1),0}).divide(1);}
 Z4 inv()const{
   Z4 p{1};for(int i=0;i<8;i++)p=p*(Z4{2}-p*(*this));assert((p*(*this)-Z4{1}).any()==0);return p;
 }
 bool pos()const{return (a+b+c+d)%2==0;}
};
constexpr Z4 z4[4]={{1},{0,1},{0,0,1},{0,0,0,1}};
using Mat=array<Z4,8>;
using VecU=Row<18>;
using SetU=Rows<18>;
constexpr int RU=8192;
int val(Z4 z){
    if(!z.any())return 127;
    int k=0;while(z.pos()){assert(k<26);z=(z*Z4{1,1,1,1}).divide(1);k++;}
    return k;
}
Mat eval(F c){
   Mat a{};
   for(int i:{0,4}){
       Z4 z{};
       for(int k=0;k<4;k++){
          int x=0;for(int j=0;j<8;j++)x+=c[mode[j]]*top120::rows[i+k][j];
          assert(x%8==0);z=z+z4[k]*(x/8);
       }
       for(int g=0;g<4;g++)a[i+g]=z.shift(g);
   }
   return a;
}
// Congruences through R_16, projected to the seven C coordinates.
struct UC{
  // unknowns 0..2=l1,l5,l4 ; 3..9=b1..b7 ; 10..16=x1..x7 ; 17 = 1
  SetU raw;
  VecU a{};

  int Vmask;
  UC(Basis W,F u){
    Vmask=0;for(int i=1;i<8;i++)if(u[i])Vmask|=1<<i;
    VecU enc[5][8][8]{};
    for(int i=0;i<7;i++){
       int j=mode[i];
       enc[0][0][i][9+j]=1;enc[1][0][i][2+j]=1;
       if(i<2)enc[2][1][i][i]=1;
       else if(i==6)enc[2][0][i][2]=1;
       else{
          enc[3][1][i][17]=128*u[j];enc[3][3][i][17]=(i<4?-128:128)*u[j];
       }
    }
    Basis B[2];
    for(int r=0;r<8;r++){
        F a=at(r,0,RU),b=act(4,at(r,1,RU));
        B[0][r]=residue(prod(phi,a)+prod(one-phi,b),RU);
        B[1][r]=residue(a+b,RU);
    }
    for(int k=0;k<5;k++){
        int m=1<<k;
        for(int l=0;l<max(1,m/2);l++){
            for(auto c:top120::rows){
                VecU r{};
                for(int i=0;i<8;i++)for(int j=0;j<18;j++)r[j]+=c[i]*enc[k][l][i][j];
                for(auto&v:r)v=rem2(ll(v)*(RU/(k?16:8)),RU);
                raw.push_back(r);
            }
            for(auto x:W)for(int f=0;f<2;f++){
                VecU r{};F a=residue(x,RU);
                for(int j=k;j>=0;j--){
                    int d=1<<max(j-1,0);
                    int mult=(j==k||(j>0&&(l&d))?1:-1)*d;
                    for(int i=0;i<8;i++){
                        int t=rem2(tr(mulp(B[f][i],a,RU)),RU);
                        for(int h=0;h<18;h++)r[h]+=mult*t*enc[j][l%d][i][h];
                    }
                    a=residue(act(5,mulp(a,a,RU)),RU);
                }
                for(auto&v:r)v=rem2(ll(v)*(16/m),RU);
                raw.push_back(r);
            }
        }
    }
    raw=echelon(raw,RU);
  }
  SetU H;
  int mask,s;
  F bound;
  template<class Fn>void rec(int i,Fn& done){
     if(i<10){
         F c{};for(int j=1;j<8;j++)c[j]=a[9+j];
         if(c==F{})return;
         auto r=eval(c);int v=val(r[0]);
         if(v<2||v>=32||v!=val(r[4]))return;
         done(c,v);return;
     }
     int j=i-9;
     int h=mask>>j&1?bound[j]:0;
     auto& r=H[i];int t=inner_product(a.begin()+i+1,a.end(),r.begin()+i+1,0);
     int d=r[i];if(t%d)return;
     int k=RU/d;
     for(int l=-h+rem2(h-t/d,k);l<=h;l+=k){a[i]=l;rec(i-1,done);}
  }
  template<class Fn>void run(Support S,int E,Fn& done){
     auto [m,d,g]=S;mask=m;s=8>>g;assert((E&m)||!Vmask);
     SetU R=raw;
     auto zero=[&](int j){VecU z{};z[j]=1;R.push_back(z);};
     for(int i=1;i<8;i++){
        if(!(mask>>i&1))zero(9+i);
        if(!(mask>>i&1)||((i&2)&&!(E>>i&1)))zero(2+i);
        int f=(i&2)?(E>>i&1?32:64):64;
        bound[i]=isqrt(8*64*f/s);
     }
     if(!(mask>>1&1))zero(0);
     if(!(mask>>5&1))zero(1);
     if(!(mask>>4&1))zero(2);
     H=echelon(R,RU);
     if(H[17][17]!=RU)return;
     a[17]=1;rec(16,done);
  }
};
using Wt=array<uint8_t,32>;
using Orb=array<Wt,2>;
struct Type {
   int s;
   Orb r;
   bool operator==(const Type& h)const{return s==h.s&&r==h.r;}
   bool operator<(const Type& h)const{return tie(s,r)<tie(h.s,h.r);}
};
Z4 invpi(Z4 z,int v){
   for(int i=0;i<v;i++)z=(z*Z4{1,1,1,1}).divide(1);
   return z;
}
Wt ratio(Mat u,int h,int v){
    Wt w{};int k=0;
    auto b=invpi(u[h],v).inv();
    for(int g=0;g<8;g++){
        auto y=invpi(u[h^g],v)*b*sign(2,g)-Z4{1};
        w[k++]=y.a&15;w[k++]=y.b&15;w[k++]=y.c&15;w[k++]=y.d&15;
    }
    return w;
}
Wt goal(){
   Wt w{};
   for(int i=1;i<8;i++)if(sign(i,6)<0)w[4*i+1]=w[4*i+3]=8;
   return w;
}
int mate(int E,int M){
   for(int g=1;g<8;g++){
       int a=0,b=0;
       for(int i=1;i<8;i++)if(M>>i&1){
          int v=sign(g,i)>0?1:2;a|=v;
          if(E>>i&1)b|=v;
       }
       if(a==3&&b!=3)return g;
   }
   return -1;
}
int plusmask(int i,int j){return (1<<i)|(1<<j);}
// Group the local rows by their lists of ratios at the four positions.
struct UTable {
 int i,j,e;
 using Row=pair<F,int>;
 map<Type,vector<Row>> tab[3];
 UTable(int i,int j,Basis W):i(i),j(j),e(plusmask(i,j)){
    for(int k=0;k<3;k++){
       F u{};u[i]=k==0?1:k==1?2:0;u[j]=k==0?1:k==1?0:2;
       UC t(W,u);
       for(auto S:supports())if((S.mask&t.Vmask)==t.Vmask&&S.d<=(k?2:4)){
          int h=mate(t.Vmask,S.mask),s=(8>>S.g)/(k?1:2);assert(s<=2);
          auto done=[&](F c,int v){
             if(v<6)return;
             auto y=eval(c);Type z{};
             z.s=s;
             z.r[0]=ratio(y,0,v);
             if(s==2){z.r[1]=ratio(y,h,v);sort(z.r.begin(),z.r.end());}
             tab[k][z].push_back({c,S.mask});
          };
          t.run(S,e,done);
       }
    }
 }
};
using Quad=array<Wt,4>;
Wt add(Wt a,const Wt& b,int k=1){
    for(int i=0;i<32;i++)a[i]=(a[i]+k*b[i])&15;
    return a;
}
vector<F> Crows;
vector<F> makec(int n=12){
 vector<F> D;
 for(int i=-3;i<=3;i++)for(int j=-3;j<=3;j++)for(int k=-3;k<=3;k++){
   int r=-i-j-k;if(i*i+j*j+k*k+r*r<=n)D.push_back({i,j,k,r});
 }
 return D;
}
bool works(Quad a,const F& c,const Wt& goal){
 for(int i:{9,11,17,19})if(((c[0]*a[0][i]+c[1]*a[1][i]+c[2]*a[2][i]+c[3]*a[3][i]-goal[i])&15)!=0)return false;
 for(int i=0;i<32;i++)if(((c[0]*a[0][i]+c[1]*a[1][i]+c[2]*a[2][i]+c[3]*a[3][i]-goal[i])&15)!=0)return false;
 return true;
}
struct Group {
 vector<Type> terms;
 Orb data{};
 Wt sum;
 void build(){
    int k=0;
    for(auto& t:terms)for(int i=0;i<t.s;i++)data[k++]=t.r[i];
    assert(k==2);
    sum=add(data[0],data[1]);
 }
};
using Gs=vector<Group>;
using Map=map<Wt,Gs>;
Map groups(UTable& T,int k){
  Map G;
  auto take=[&](Group g){g.build();G[g.sum].push_back(g);};
  if(k==3){
     for(auto&[x,v]:T.tab[1])if(x.s==1)for(auto&[y,w]:T.tab[2])if(y.s==1&&x==y)take(Group{{x,y}});
  }else{
     for(auto&[x,v]:T.tab[k]){
        if(x.s==2)take(Group{{x}});
        else for(auto&[y,w]:T.tab[k])if(y.s==1&&!(y<x))take(Group{{x,y}});
     }
  }
  return G;
}

bool symmetric(const vector<F>& rows){
    int z[4][4]={};
    auto rec=[&](auto&& rec,int i)->bool{
        if(i==4)return true;
        for(auto& c:rows){
            bool ok=true;
            for(int k=0;k<i;k++)if(z[k][i]!=c[k])ok=false;
            if(!ok)continue;
            for(int k=i;k<4;k++)z[i][k]=c[k];
            if(rec(rec,i+1))return true;
        }
        return false;
    };
    return rec(rec,0);
}
// Match the lists, then test the symmetric four by four restriction of N.
struct Match {
  UTable& T;
  Map R[4];
  Wt goal;
  int k;
  vector<pair<Group,Group>> ok[3];
  Match(UTable& T,Wt goal):T(T),goal(goal){
     for(int i=0;i<4;i++)R[i]=groups(T,i);
  }
  void matchrow(Group& A,Group& B){
      Quad v={A.data[0],A.data[1],B.data[0],B.data[1]};
      vector<F> good;
      for(auto& c:Crows){
          if(k==2&& (c[0]+c[1]||c[0]*c[0]+c[2]*c[2]>4))continue;
          if(!works(v,c,goal))continue;
          if(k==2){
             auto b=c;b[2]=-b[2];b[3]=-b[3];
             if(!works(v,b,goal))continue;
          }
          good.push_back(c);
      }
      if(!symmetric(good))return;
      ok[k].push_back({A,B});
  }
  void run(){
    for(k=0;k<3;k++){
       auto& a=R[k==2?1:0];auto& b=R[k==0?0:k==1?3:2];
       for(auto&[X,L]:a){
         auto neg=add(Wt{},X,-1);if(k==2&&X!=neg)continue;
         auto it=b.find(neg);if(it==b.end())continue;
         for(auto& x:L)for(auto& y:it->second)matchrow(x,y);
       }
       if(k==1)assert(ok[k].empty());
    }
  }
};
// A restore pass with this output callback.
struct Vac {
   int i,j,e;
   set<F> all;
   set<pair<int,int>> points;
   explicit Vac(int i,int j):i(i),j(j),e(plusmask(i,j)){}
   void record(const Z& x){
       F y{};y[0]=64;
       for(int l=0;l<7;l++)y[mode[l]]=x[old[l+7]];
       all.insert(y);
   }
   void visit(Lifts& r,int l){
       if(l<0){record(r.a);return;}
       if(l==13){
          for(int t=10;t<=13;t++){
              auto& w=r.rows[t];
              if(inner_product(r.a.begin()+t,r.a.end(),w.begin()+t,0)%D)return;
          }
          l=9;
       }
       auto& b=r.rows[l];int h=r.h[l],d=b[l];
       int t=inner_product(r.a.begin()+l+1,r.a.end(),b.begin()+l+1,0);
       if(t%d)return;
       int k=D/d;
       for(int a=-h+rem2(h-t/d,k);a<=h;a+=k){r.a[l]=a;visit(r,l-1);}
   }
   void restore(spec120::Search& R){
       for(auto v:R.records){
          bool ok=true;
          for(int l=1;l<8;l++)if(v[6+l]!=(e>>l&1)*8)ok=false;
          if(!ok)continue;
          R.lifts.run(v);
          visit(R.lifts,16);
       }
       for(auto y:all){
          auto m=eval(y);
          for(auto& w:m){assert(val(w)==2);w=w.strip();}
          for(int g=1;g<8;g++){
             Z4 a[2]{};
             for(int h=0;h<8;h++){
                 Z4 f=m[g^h]*m[h].inv()*sign(2,g)-Z4{1};
                 Z4 d=sign(6,g)<0?Z4{0,2,0,U(-2)}:Z4{};
                 assert((f-d).div(4));
                 int l=sign(i^j,h)<0;
                 a[l]=a[l]+f;
             }
             assert(a[0].div(16)&&a[1].div(16));
          }
          points.insert({y[i],y[j]});
       }
   }
};
using Inventory=array<int,4>;
void inspect(int id,Match& M,Vac& V,int k){
   UTable& T=M.T;
   int i=T.i,j=T.j;
   set<Inventory> records;
   ll count=0;
   for(auto& [A,B]:M.ok[k]){
      vector<pair<int,Type>> R;
      for(auto& x:A.terms)R.emplace_back(k==2?1:0,x);
      for(auto& x:B.terms)R.emplace_back(k==2?2:0,x);
      F z{},w{};
      auto step=[&](auto&& step,int l,int a,int b,F energy,Inventory masks)->void{
          if(l==int(R.size())){
              if(a%8||b%8||!V.points.count({a/8,b/8}))return;
              if(a*a/8+energy[i]>8*64*32||b*b/8+energy[j]>8*64*32)return;
              ++count;
              sort(masks.begin(),masks.end());records.insert(masks);
              assert(i==2);
              if(k==2){
                 assert(masks==(Inventory{0,0,min(20,V.e),max(20,V.e)}));
                 return;
              }
              assert(j==3||j==7);
              int m=j==3?60:150;
              if(masks==(Inventory{0,0,m,m})){
                 assert(min(z[0],z[1])==6&&max(z[0],z[1])==10);
                 assert(!w[0]&&!w[1]&&!b);
                 assert(energy[4]>=1024);
                 return;
              }
              if(masks==(Inventory{0,min(m,V.e),V.e,max(m,V.e)}))return;
              assert(!masks[0]&&!masks[1]&&(masks[2]==m||masks[3]==m));
              int other=masks[2]==m?masks[3]:masks[2];
              assert(other==204||other==(j==3?14:164));
              return;
          }
          auto [u,t]=R[l];int s=t.s*(u?1:2);
          for(auto& [c,m]:T.tab[u].at(t)){
             F a2=energy;bool ok=true;
             for(int h=1;h<8;h++){
                a2[h]+=s*c[h]*c[h];
                if(a2[h]>8*64*((h==i||h==j)?32:64))ok=false;
             }
             if(!ok)continue;
             masks[l]=m;z[l]=val(eval(c)[0]);w[l]=c[j];
             step(step,l+1,a+s*c[i]*(u==2?0:u==1?2:1),
                   b+s*c[j]*(u==1?0:u==2?2:1),a2,masks);
          }
      };
      step(step,0,0,0,{},{});
   }
   cout<<" k"<<k<<" count "<<count<<" masks";
   for(auto v:records){
      cout<<" [";
      for(auto z:v)if(z){ for(int h=1;h<8;h++)if(z>>h&1)cout<<h;cout<<","; }
      cout<<"]";
   }
   cout<<endl;
}
void solve(int id,Basis W){
   if(id<1100||id>1160)return;
   spec120::Search R;R.go(id,W);
   for(auto [i,j]:{pair(2,3),pair(2,6),pair(2,7),pair(3,7)}){
       Vac V(i,j);V.restore(R);
       if(V.all.empty())continue;
       UTable T(i,j,W);
       Match M(T,goal());M.run();
       cout<<id<<" pair "<<i<<j<<" vac "<<V.all.size()<<endl;
       inspect(id,M,V,0);inspect(id,M,V,2);
   }
}
}
#ifndef OCTMULTIPAIR_INCLUDE
int main(){
   spec120::load();
   pairs120::Crows=pairs120::makec();
   spec120::foreach(pairs120::solve);
}
#endif
