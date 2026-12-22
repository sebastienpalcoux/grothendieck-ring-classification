#define OCT60_FURTHER
#include "oct60gram.cc"

namespace pack {
using gg::Ga;
using gg::Gs;
using gg::D5;
using gg::dd;
using gg::Orbit;
using gg::Coord;
using low::Row;
Basis order(int a,int b){
 return {one,F{0,4,0,12,0,4,0,8},F{0,0,2,0,0,8*a,6},F{0,0,0,16,0,8},
         F{0,0,0,0,4,8*b,4},mon(5,16),mon(6,8),mon(7,16)};
}
int eta(int g){return (g&2)?-1:1;}
bool divisible(F a,int d){
   for(int x:a)if(rem(x,d))return false;
   return true;
}
const Basis L={
  F{4,0,0,0,8,0,8}, F{0,1,0,3,0,1},F{0,0,8,0,0,0,8},
  mon(3,8),F{0,0,0,0,16,0,16},mon(5,2),mon(6,32),mon(7,4)};
// A local lift at precision n must satisfy Tr(q H) = 0 mod 2^(n+1).
void coset(const Basis& H,bool first){
   if(first){
     assert(index2(L)==20);
     for(auto a:L)assert(test(H,a,64));
   }
   assert(index2(H)==20&&degree(H)==1);
   int count=0;
   for(auto [i,z]:U){
      if((i>>8)&1)continue;
      while(residue(z)!=one)z=z*generator;
      auto check=[&](auto&self,F a,int n)->void{
         if(!test(H,a,2<<n))return;
         if(n==5){
            assert(i==1791);
            count++;
            if(first){
               assert(rem(a[0],8)==4);
               F b=a-expand(a,G[4]);
               assert(divisible(b+expand(b,G[1])-16*one,32));
            }
            return;
         }
         for(F b:lifts[n])self(self,a*b,n+1);
      };
      check(check,z,1);
   }
   assert(count>0);cout<<count<<" ";
}
Ga quot(Ga a,Ga b,int m=128){
   Ga t=a*b.inv();
   int d=b.norm();assert(d);
   int k=d&-d;
   assert(t.zero(k));
   return (Ga{t.a/k,t.b/k}*rem(invodd(d/k),m)).red(m);
}
Gs row(Row R){
   Gs c;
   for(int g=0;g<8;g++){
      Ga t{64,0};
      for(int i=0;i<5;i++)t=t+(i<2?Ga{R[i],0}:Ga{0,R[i]})*gg::four(i+1,g);
      assert(t.zero(8));
      c[g]={t.a/8,t.b/8};
   }
   return c;
}
Gs translate(Gs c,int g){
   Gs t;
   for(int i=0;i<8;i++)t[i]=c[dd[i][g]];
   return t;
}
// Scalar difference for the two possible common periods.
void scalar(const Gs& c){
   for(int h:{4,5}){
      for(int j=-1;j<8;j++){
          F w=(j<0?L[0]+L[1]:(j<2?2:1)*L[j]);
          F r{},u{};
          for(int g=0;g<8;g++){
             Ga v=(Ga{1,0}-quot(c[dd[g][h]],c[g]))*eta(g);
             F a=expand(w,G[g]);r=r+v.a*a;u=u+v.b*a;
          }
          assert(divisible(2*u,128));
          assert(divisible(r+s*u-(j<0?64:0)*one,128));
      }
   }
}
using Matrix=array<Gs,8>;
void add(Matrix& F,const Gs& A,int k){
   for(int j=0;j<8;j++){
      Ga r=quot(A[j],A[0])*k;
      for(int i=0;i<8;i++)F[i][j]=F[i][j]+A[i]*r;
   }
}
bool congruent(const Matrix& A,const Matrix& B){
   for(int i=0;i<8;i++)for(int j=0;j<8;j++)
      if(!(A[i][j]-B[i][j]).zero(128))return false;
   return true;
}
// The large real orbit at phase -1, with the pure phase at +1.
int phasecheck(const Gs& c,const Gs& v){
   for(int i=0;i<8;i++){
       Ga w{};
       for(int g=0;g<2;g++)
           w=w+v[dd[i][g]]*quot({8,0},c[g]);
       if(!w.zero(64))return 1;
   }
   for(int i=0;i<8;i++){
      Ga w{};
      for(int g=0;g<8;g++){
        Ga a=quot(c[g^1],c[g],512);
        int l=g<2?3:(g>=4&&g<6?-1:1);
        w=w+c[dd[i][g]]*(a*a-Ga{1,0})*l;
        if(g<2)w=w-v[dd[i][g]]*(a-Ga{1,0})*4;
      }
      if(!w.zero(512))return 2;
   }
   return 0;
}
struct OrderTest{
 int a;
 Basis H;
 Matrix X{};
 vector<Gs> rows;
 OrderTest(int j):a(j),H(order(j,j)){
     assert(contains(H,2*phi-one));
     for(int i=0;i<8;i++)assert(contains(H,mon(i,32)));
     coset(H,!a);
 }
 void coarse(){
   auto e=low::equations(H);
   Vec<5> count{};
   Row lo={-32,-32,-32,-32,-32}, hi={64,64,32,32,32};
   low::enumerate(e,lo,hi,nullptr,[&](const Row& R){
     if(!low::vacuum(R,20)||R[1]==64)return;
     Row l,t;
     for(int i=0;i<2;i++){l[i]=2*max(R[i],-2*R[i])-64;t[i]=64;}
     for(int i=2;i<5;i++){t[i]=64-2*abs(R[i]);l[i]=-t[i];}
     bool use=false;
     Gs c=row(R);
     low::enumerate(e,l,t,&R,[&](const Row& V){
       count[0]++;
       if(!a&&(R[0]==-32||R[0]==64||V[0]==-64)){count[1]++;return;}
       assert(R[1]==0&&abs(V[1])==64);
       assert(abs(R[3])==8||abs(R[3])==24);
       if(!a){
          assert(R[0]==0||R[0]==32);
          assert(V[0]==0||V[0]==64);
       }
       else{
          assert(R[0]==-16||R[0]==16||R[0]==48);
          assert(V[0]>=-32);
       }
       if(!a&&R[0]==0&&V[0]==64&&V[1]==64){
          int k=phasecheck(c,row(V));count[k+2]++;
       }
       use=true;
     });
     if(!use)return;
     for(Ga b:c)assert(b.a%4==0&&(b.b&1));
     Matrix Y{};
     for(int g=0;g<8;g++)add(Y,translate(c,g),eta(g));
     if(rows.empty())X=Y;
     else assert(congruent(X,Y));
     if(!a)scalar(c);
     rows.push_back(c);
   });
   for(int j:count)cout<<j<<" ";
   cout<<rows.size()<<endl;
   assert(!count[2]);
 }
};
// Collect orbits which can meet the support of the conductor-five mode.
int k5(Gs w){
   Ga t{};
   for(int i=0;i<8;i++)t=t+w[i]*eta(i);
   assert(!t.b&&t.a%64==0);
   return t.a/64;
}
vector<Orbit> candidates(const Basis&H){
   Rows<7>a;
   for(auto v:H){
      auto u=low::feature(v),w=low::feature(gg::act(2,v));
      for(int i=0;i<8;i++)a.push_back({u[i][0],w[i][0],u[i][1],u[i][2],u[i][3],w[i][3],u[i][4]});
   }
   echelon(a,7,mod);
   vector<Orbit> V;
   Coord x{};
   const D5 maxima={5120,4096,4096,3584,4096};
   for(int m:{1,2,4}){
     auto visit=[&](auto&self,int i)->void{
        if(i<0){
           auto o=gg::orbit(x);
           if(int(o.rows.size())==m&&gg::below(o.cost,maxima)){
              for(auto&w:o.rows)assert(k5(w));
              V.push_back(o);
           }
           return;
        }
        int b=a[i][i],u=0;
        for(int j=i+1;j<7;j++)u-=x[j]*a[i][j];
        u=rem(u,128);
        if(u%b)return;
        int step=max(1,128/b);
        const int id[7]={0,0,1,2,3,3,4};
        int top=maxima[id[i]]/m;
        // The sign on the stabilizer must agree with eta.
        if(m==1&&i!=2)top=0;
        if(m==2&&(id[i]==0||id[i]==3))top=0;
        if(i==0||i==4)top-=x[i+1]*x[i+1];
        int l=0;while((l+1)*(l+1)<=top)l++;
        for(x[i]=-l+rem(u/b+l,step);x[i]<=l;x[i]+=step){
           if(i==2&&(!x[i]||x[i]%32))continue;
           self(self,i-1);
        }
     };
     visit(visit,6);
   }
   return V;
}
enum Type{Pure,Small,Large,Mixed,Other};
struct Packet {
   vector<Gs> rows;
   Matrix Y{};
   int fixed=3;
   Type type=Other;
   Packet(const vector<Gs>& A):rows(A){
      bool real=true,pure=true,mixed=true,small=true,large=true;
      for(auto w:rows){
          add(Y,w,k5(w));
          for(int i=0;i<8;i++){
             Ga c=w[i];
             real&=!c.b;
             pure&=c.a==k5(w)*8*eta(i);
             mixed&=rem(c.b,2)==0&&rem(c.b,8)!=0;
             small&=rem(c.a,8)==4;
             large&=abs(c.a)==8||abs(c.a)==24;
          }
          for(int h:{4,5})if((w[h]-w[0]).norm())fixed&=~(1<<(h-4));
      }
      if(real&&pure)type=Pure;
      if(real&&small&&rows.size()==4)type=Small;
      if(real&&large&&!pure&&rows.size()==4)type=Large;
      if(mixed&&pure){
         for(auto&w:rows)assert(abs(k5(w))==1);
         type=Mixed;
      }
      if(type==Small||type==Large){
          auto w=rows[0];
          for(int i=0;i<8;i++)w[i]=w[i]*k5(rows[0]);
          for(int j=0;j<4;j++){
             Gs q=translate(w,2*j);
             bool found=false;
             for(Gs a:rows) {
                bool ok=true;
                for(int i=0;i<8;i++)if((q[i]-a[i]*(eta(2*j)*k5(a))).norm())ok=false;
                if(ok)found=true;
             }
             assert(found);
          }
          for(int j=0;j<4;j++)rows[j]=translate(w,2*j);
          if(type==Large){
             int n=0;
             for(int j=0;j<4;j++){
                int u=w[2*j].a*eta(2*j);
                if(u==24)n++;
                if(u!=8)assert((u==24||u==-8)&&u+w[2*j^4].a*eta(2*j)==16);
             }
             assert(n==1);
          }
      }
   }
};
vector<Packet> packets(const vector<Orbit>& V,D5 limits){
   vector<Packet> A;vector<Gs> rows;
   auto visit=[&](auto&self,int j,D5 cap)->void{
       if(!cap[1]){A.emplace_back(rows);return;}
       for(int i=j;i<int(V.size());i++)if(gg::below(V[i].cost,cap)){
          int n=rows.size();
          rows.insert(rows.end(),V[i].rows.begin(),V[i].rows.end());
          self(self,i,gg::minus5(cap,V[i].cost));
          rows.resize(n);
       }
   };
   visit(visit,0,limits);
   return A;
}
bool accepts(const Matrix& X,const Matrix& Y,const Matrix& Z,int v){
   for(int i=0;i<8;i++)for(int j=0;j<8;j++){
      if(!(Y[i][j]+Z[i][j]).zero(64))return false;
      if(!(X[i][j]+(Y[i][j]-Z[i][j])*v).zero(128))return false;
   }
   return true;
}
// Two short real orbits. Work with the three blocks of 8 C.
using Quad=Vec<4>;
int norm(Quad a){return a[0]*a[0]+a[1]*a[1]+a[2]*a[2]+a[3]*a[3];}
bool small(const OrderTest& o,const Packet& J,const Packet& H,int v){
    Matrix a;
    F u,k;
    for(int j=0;j<8;j++){
       a[j]=(j<4?J:H).rows[j%4];
       u[j]=rem(invodd(a[j][0].a/4),128);
       k[j]=(j<4?1:-1)*(j%2?-1:1);
    }
    F L{};
    for(auto& c:o.rows)for(int j=0;j<8;j++){
        Ga x{};
        for(int g=0;g<8;g++)x=x+quot(c[dd[g][2]],c[g])*(eta(g)*a[j][g].a);
        if(&c==&o.rows[0])L[j]=rem(x.a,128);
        assert((x-Ga{L[j],0}).zero(128));
    }
    vector<Quad> U,T;
    for(int x=-8;x<=8;x++)for(int y=-8;y<=8;y++){
       Quad q={x,y,4*v-x+2*y,y};if(norm(q)<=64)U.push_back(q);
       for(int z=-8;z<=8;z++){
          Quad w={x,y,z,4*v+x-y+z};if(norm(w)<=64)T.push_back(w);
       }
    }
    F b;
    for(int j=0;j<8;j++)b[j]=8*v*k[j]*u[j]*(a[j][2].a/4);
    for(Quad t:T){
       vector<Quad> E[2];
       for(Quad q:U){
         if(norm(q)+norm(t)>64)continue;
         for(int e:{0,1}){
            bool ok=true;
            for(int i=0;i<4;i++){
              int z=L[i+4*e];
              for(int j=0;j<4;j++){
                 z+=q[rem(i-j,4)]*b[j+4*e];
                 z+=t[rem(e?j-i:i-j,4)]*b[j+4*(1-e)];
              }
              if(rem(z,128))ok=false;
            }
            if(ok)E[e].push_back(q);
         }
       }
       for(Quad p:E[0])for(Quad q:E[1]){
           Basis D;
           for(int i=0;i<4;i++)for(int j=0;j<4;j++){
             D[i][j]=p[rem(i-j,4)];
             D[i+4][j+4]=q[rem(i-j,4)];
             D[i][j+4]=D[j+4][i]=t[rem(i-j,4)];
           }
           bool ok=true;
           for(int i=0;i<8&&ok;i++)for(int j=0;j<=i;j++){
             int z=0;
             for(int h=0;h<8;h++)z+=D[i][h]*D[j][h]*k[h]*u[h];
             if(rem(z,8))ok=false;
           }
           if(ok)return true;
       }
    }
    return false;
}
void check(const OrderTest& o,int v){
   auto V=candidates(o.H);
   D5 c=v==1?D5{o.a?5120:4096,4096,2048,2048,2048}:D5{o.a?3072:2048,4096,4096,3584,4096};
   auto A=packets(V,c);
   auto B=packets(V,c);
   Vec<8> count{};
   for(auto& J:A)for(auto& H:B){
      if(!accepts(o.X,J.Y,H.Y,v))continue;
      count[0]++;
      if(!o.a&&(J.fixed&H.fixed)){count[1]++;continue;}
      Type a=J.type,b=H.type;
      if((a==Small||a==Large)&&b==Mixed){count[2]++;continue;}
      if((b==Small||b==Large)&&a==Mixed){count[3]++;continue;}
      if(a==Small&&b==Small){
          count[4]++;
          assert(!small(o,J,H,v));
          continue;
      }
      if(!o.a&&v==1){
         if(a==Large){count[5]++;continue;}
         if(b==Large&&a==Pure){count[6]++;continue;}
      }
      count[7]++;
   }
   assert(!count[7]);
   cout<<V.size()<<" "<<A.size()<<" "<<B.size()<<" ";
   for(int t:count)cout<<t<<" ";
   cout<<endl;
}
}
#ifndef OCT60_PACK_EXTRA
int main(){
  for(int j=0;j<7;j++)for(int& a:fu[j])cin>>a;
  for(int j=0;j<10;j++){
     int k;cin>>k;
     for(int& a:U[k])cin>>a;
  }
  assert(cin&&U.size()==10);
  setup();gg::field();gg::setupstable();
  for(int j=0;j<=1;j++){
     pack::OrderTest o(j);
     o.coarse();
     for(int v:{1,-1})pack::check(o,v);
  }
}
#endif
