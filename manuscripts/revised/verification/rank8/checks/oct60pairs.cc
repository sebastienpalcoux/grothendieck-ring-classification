#include "oct60scan.hpp"

namespace pairs60{
using namespace gg;
// The scale for Fourier coefficients in a Gram row is P=8192.
// Low rotation rows are read on scale 64. Off-induction entries are
// scaled by d=32,64. Only the phase one and minus one rows are needed.
using low::Row;
int idx(int g){return g&2?-1:1;}
using Residue=Vec<6>;
using Sums=set<Residue>;

Residue combine(Residue x,Residue y,int m){
   for(int i=0;i<6;i++)x[i]=rem(x[i]+y[i],m);
   return x;
}

int weight(const Gs& a,int d){
   int k=0;
   for(int i=0;i<8;i++)k+=idx(i)*a[i].a;
   assert(k%d==0);
   return k/d;
}

// A ratio at equal valuation in the Gaussian integers.
Ga quotient(Ga a,Ga b,int m){
   int t=b.norm(),v=t&-t;assert(t);
   Ga y=a*b.inv();
   assert(y.zero(v));
   return (Ga{y.a/v,y.b/v}*rem(invodd(t/v),m)).red(m);
}

// At the three local induction characters with indices 1,2,3.
Residue addrow(Residue r,const Gs& a,int k,int d,Ga b={}){
    for(int j=1;j<=3;j++){
       Ga z=quotient(a[j],a[0],4*d);
       Ga x=((z*z).red(4*d)*a[0])*k-b*z;
       r[2*j-2]=rem(r[2*j-2]+x.a,4*d);
       r[2*j-1]=rem(r[2*j-1]+x.b,4*d);
    }
    return r;
}

struct Columns {
    int d;
    vector<Orbit> off;
    Sums levels[5];

    ll tests=0;
    bool prepared=false,shortlist=false;
    void prepare(const Basis& h){
       if(prepared)return;
       prepared=true;
       d=1<<(index2(h)/4+1);
       assert(contains(h,2*phi-one));
       for(int i=0;i<8;i++)for(auto b:h)assert(contains(h,expand(b,G[i])));
       // Order of the coordinates a,b,k,l,m of an off-induction row
       // with zero projection at twenty.
       Rows<5> a;
       for(auto b:h){
          auto u=low::feature(b),v=low::feature(act(2,b));
          for(int i=0;i<8;i++)a.push_back({u[i][0],v[i][0],u[i][1],u[i][2],u[i][4]});
       }
       echelon(a,5,mod);
       Vec<5> val{};
       auto go=[&](auto&self,int j)->void{
          if(j==-1){
              auto o=orbit({val[0],val[1],val[2],val[3],0,0,val[4]});
              if(o.rows.empty())return;
              if(!below(o.cost,D5{2*d*d,d*d,d*d/2,0,d*d/2}))return;
              for(auto& r:o.rows)assert(abs(weight(r,d))<=2);
              off.push_back(move(o));return;
          }
          int L=a[j][j],b=0;
          for(int i=j+1;i<5;i++)b-=val[i]*a[j][i];
          b=rem(b,2*d);
          if(b%L)return;
          int step=max(1,2*d/L);
          int cap=j<2?2*d*d:j==2?d*d:d*d/2;
          if(!j)cap-=val[1]*val[1];
          int t=0;while((t+1)*(t+1)<=cap)t++;
          for(int x=-t+rem(b/L+t,step);x<=t;x+=step){
             if(j==2&&x%(d/2))continue;
             val[j]=x;self(self,j-1);
          }
       };
       go(go,4);
    }
    void residues(){
       if(shortlist)return;
       shortlist=true;
       levels[0].insert(Residue{});
       for(auto&o:off){
          if(!o.cost[1])continue;
          int n=o.cost[1]/(d*d/4);
          Residue r{};
          for(auto& a:o.rows)r=addrow(r,a,weight(a,d),d);
          for(int i=n;i<=4;i++)for(auto w:levels[i-n])
              levels[i].insert(combine(w,r,4*d));
       }
    }
    void exclude(const Basis& A,const Regular& w){
        prepare(A);residues();
        Residue r{};
        for(int g=0;g<8;g++){
           Gs a;for(int i=0;i<8;i++)a[i]=w.a[0][dd[i][g]];
           r=addrow(r,a,-1,d,w.a[1][g]*(-1-idx(g)));
        }
        Residue target{3*d,0,d,0,d,0};
        assert(r==target);
        for(auto x:levels[4])assert(!levels[4].count(combine(r,minus(x),4*d)));
    }
    static Residue minus(Residue r){
        for(int&x:r)x=-x;return r;
    }
    void divisible(const Basis& A,const Regular& w,const Z& z){
        prepare(A);
        auto cost=shells(z,d)[0].cost;
        assert((cost[2]%64)==32&&(cost[4]%64)==32&&cost[3]==0);
        for(auto& o:off){
           if(!below(o.cost,cost))continue;
           if(!((o.cost[2]|o.cost[4])&63))continue;
           tests++;
           assert(!accepts(o,w));
        }
    }
};

struct End {
  Columns cols;
  void operator()(const Basis& H,const Regular& w,const Z& z,array<ll,12>& n){
     // Higher masses at 12, 20 and 60, and at the two even modes.
     D5 high{};
     for(int j=0;j<5;j++)high[j]=P-through(j,z[T+j],z[V+j],z[N+j]);
     if(high!=D5{}){
        if(high[4])swap(high[2],high[4]);
        D5 expected{0,0,high[2],0,0};
        assert(high==expected&&high[2]>0&&high[2]<P);n[8]++;return;
     }
     assert(z[T+1]==P&&z[R+1]==0&&z[V+1]==P);
     assert(z[T+3]==0&&abs(z[V+3])==P);
     if(z[V]==7*P/8){
         cols.divisible(H,w,z);n[9]++;
     }else{
         cols.exclude(H,w);n[10]++;
     }
  }
};
void run(int j,Basis H){
 End p;
 auto n=oct60scan::run(H,p);
 cout<<index2(H)<<" "<<j;
 for(auto t:n)cout<<" "<<t;
 cout<<" "<<p.cols.off.size()<<" "<<p.cols.tests<<" "<<p.cols.levels[4].size()<<endl;
}
}
int main(){
 low::init();gg::inputs();gg::field();gg::setupstable();
 for(int i:{1201,1224}){
    auto a=U.at(i);
    while(residue(a)!=one)a=a*generator;
    auto b=expand(a,G[2])*inverse(a);
    for(int j=0;j<8;j++)assert(!((b[j]-s[j])&1));
 }
 for(int h:{16,20}){
    int n=0,total=0;
    for(auto&it:orders)if(index2(it.first)==h){
       auto& S=it.second;total++;
       if(!S.count(1201)&&!S.count(1224)){if(h==20)assert(S==set<int>{1791});continue;}
       assert((S==set<int>{1201,1224}));
       auto& H=it.first;
       if(h==20&&n==4){
          cout<<h<<" "<<n;for(auto a:H)for(int x:a)cout<<" "<<x;cout<<endl;
       }else pairs60::run(n,H);
       n++;
    }
    assert(n==8 && total==(h==16?456:86));
 }
}
