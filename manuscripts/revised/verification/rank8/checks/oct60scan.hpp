// Enumeration with the first two local rotations, through the level-four
// masses, before solving for the masses at sixteen.
#pragma once
#define OCT60_FURTHER
#include "oct60gram.cc"

namespace oct60scan {
using namespace gg;
using low::Row;
template<class End>
struct Pass {
  Eq a;
  array<ll,12> n{};
  int local=0,d;
  Basis H; End& end;
  Z z{};
  Regular w;
  Pass(Basis H,End& end):a(equations(H)),d(index2(H)/4+1),H(H),end(end){z[X]=P;}
  bool acceptsrow(int l){
     ll t=0;
     for(int k=l;k<31;k++)t+=ll(a[l][k])*z[k];
     return rem(t,M)==0;
  }
  void visit(int l){
     if(l==19)n[1]++;
     if(l==9){
        n[2]++;
        for(int d=0;d<5;d++)z[T+d]=maxT(d,z[V+d],z[N+d],z[B+d]);
        for(auto& c:cuts[2])if(c.excludes(z))return;
        n[3]++; local=0;
     }
     if(l==4){
        n[4]++;
        for(auto& c:cuts[2])if(c.excludes(z))return;
        n[5]++;
        if(!local){assert(w.setup(z,d));local=w.induction()?1:2;}
        if(local==1)return;
        n[6]++;
        if(z[R]==P&&!z[T+3]){n[11]++;return;}
        n[7]++;
        end(H,w,z,n);
        return;
     }
     int d=l%5;
     ll u=0;for(int k=l+1;k<31;k++)u-=ll(a[l][k])*z[k];
     int b=a[l][l],t=rem(u,M);
     if(t%b)return;
     int step=M/b;
     int low=-P,hi=P,r=z[R+d],v=z[V+d],n=z[N+d];
     if(l>=B){}else if(l>=N){
        low=d<2?2*(2*max({r,-2*r,v})-v)-P:2*abs(v)-P;
        hi=d<2?P:P-4*abs(r);
        low+=abs(z[B+d]);hi-=abs(z[B+d]);
     }else if(l>=T){
        low=minT(d,r,v,n);hi=maxT(d,v,n,z[B+d]);
     }
     for(z[l]=low+rem(t/b-low,step);z[l]<=hi;z[l]+=step){
        if(l>=N&&l<B){
           int x=z[l];if(minT(d,r,v,x)>maxT(d,v,x,z[B+d]))continue;
        }
        visit(l-1);
     }
  }
  // The last five variables (masses at level sixteen) need not be solved for.
  void test(Row r,Row v){
     for(int i=0;i<5;i++){z[R+i]=128*r[i];z[V+i]=128*v[i];}
     n[0]++;
     // Maximize the direct tests independently before the R4 congruences.
     for(auto& f:cuts[2]){
        for(int i=0;i<5;i++){
           if(i<2){z[T+i]=(P+z[V+i])/2;continue;}
           int hi=P-abs(z[V+i]),lo=2*abs(z[R+i]);
           z[T+i]=(f.odd[i-2][0]>=f.odd[i-2][1]?hi:lo);
           z[N+i]=P-2*z[T+i];
        }
        if(f.excludes(z))return;
     }
     for(int l=30;l>=20;l--)if(!acceptsrow(l))return;
     visit(19);
  }
};
template<class End> array<ll,12> run(Basis H,End& end){
 int h=index2(H);
 auto u=low::equations(H);
 Pass<End> p(H,end);
 Row lo={-32,-32,-32,-32,-32}, hi={64,64,32,32,32};
 low::enumerate(u,lo,hi,nullptr,[&](const Row&r){
     if(!low::vacuum(r,h)||r[1]==64)return;
     Row l,t;
     for(int i=0;i<2;i++){l[i]=2*max(r[i],-2*r[i])-64;t[i]=64;}
     for(int i=2;i<5;i++){t[i]=64-2*abs(r[i]);l[i]=-t[i];}
     low::enumerate(u,l,t,&r,[&](const Row&v){
        if(min({abs(v[2]),abs(v[3]),abs(v[4])})==64)return;
        p.test(r,v);
     });
 });
 return p.n;
}
}
