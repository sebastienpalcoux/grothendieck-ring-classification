#include "octforty.hpp"
using powerword=vector<int>;
struct LatticeP {
 int d,m;vector<vector<int>>R;
 LatticeP(int d,int m):d(d),m(m),R(d,vector<int>(d)){for(int i=0;i<d;i++)R[i][i]=m;}
 bool apply(vector<int> x,bool insert){
    for(int i=0;i<d;i++){
      int h=rem2(x[i],m);if(!h)continue;
      int z=lowbit(h);
      if(z<R[i][i]){
          if(!insert)return false;
          int f=invodd(h/z,m);for(int k=i;k<d;k++)x[k]=rem2(ll(f)*x[k],m);
          swap(x,R[i]);h=x[i];
      }
      for(int k=i+1;k<d;k++)x[k]=rem2(x[k]-ll(h/R[i][i])*R[i][k],m);
    }
    return true;
 }
};
vector<powerword> words(vector<int> l,int start,int end){
    vector<powerword> W;powerword w;
    auto rec=[&](auto&& self,int i)->void{
      if(w.size()>=start)W.push_back(w);
      if(w.size()>=end)return;
      for(int h=i;h<l.size();h++){w.push_back(l[h]);self(self,h);w.pop_back();}
    };rec(rec,0);return W;
}
F divrho(F x){return half(prod(x,F{1,0,0,0,-1,0,1,-1}));}
F multK(F x,F y,int m){F w{};for(int i=0;i<8;i++)if(x[i])for(int j=0;j<8;j++)if(y[j])w=w+rem2(ll(x[i])*y[j],m)*table[i][j];return residue(w,m);}
int pmod=1<<16;
F powK(F x,int n){F r=one;for(;n;n/=2,x=multK(x,x,pmod))if(n%2)r=multK(r,x,pmod);return r;}
F sub(F a){return residue(a,pmod);}
F quotient(F a,int k){
  int f=k/4;for(int i=0;i<f;i++)a=half(a);
  for(int i=0;i<k%4;i++)a=divrho(a);
  static F v=powK(half(prod(prod(rho,rho),prod(rho,rho))),6*pmod-1);
  return multK(sub(a),powK(v,f),pmod);
}
const vector<powerword> WW=words(vector<int>{1,2,3,4,5,6,7},1,4);
constexpr int high=65536;
int vpi(F a){
   int k=0;
   while(k<64&&all_of(a.begin(),a.end(),[](int i){return i%2==0;})){a=half(a);k+=4;}
   for(;k<64&&!modpi(a);k++)a=divrho(a);
   return k;
}
F scalec(F a,int c){for(int& x:a)x=rem2(ll(x)*c,high);return a;}
Basis matrixker(const Rows<8>& rows){
  Basis A=basis;
  for(F r:rows){
    int p=high,l=-1;F w{};
    for(int i=0;i<8;i++){
       ll s=0;for(int j=0;j<8;j++)s+=ll(A[i][j])*r[j];w[i]=rem2(s,high);
       int d=lowbit(w[i]);if(d&&d<p)p=d,l=i;
    }
    if(l<0)continue;
    A[l]=scalec(A[l],invodd(w[l]/p,high));
    for(int i=0;i<8;i++)if(i!=l&&w[i])A[i]=sub(A[i]-scalec(A[l],w[i]/p));
    A[l]=scalec(A[l],high/p);
  }
  return A;
}
struct Strat {
 F a;Basis B;int k,n;bool target;
};
struct Strata{
 int q,j,d;
 vector<Strat> all;
 void layers(F a,Basis B,int h,int t,bool p){
   int n=8/__builtin_popcount(h);
   // Minimum-valuation adapted basis. Reduce collinear initial terms.
   for(int i=0;i<8;i++){
      int p=i;
      for(int b=i+1;b<8;b++)if(vpi(B[b])<vpi(B[p]))p=b;
      swap(B[p],B[i]);
      int k=vpi(B[i]);if(k==64)break;
      for(int b=i+1;b<8;b++){
          int l=vpi(B[b]);
          if(l%4!=k%4||l==64)continue;
          F r=sub(B[b]-scalec(B[i],1<<((l-k)/4)));
          if(vpi(r)>l)B[b]=r;
      }
   }
   int stop=p?j+8:2*d;
   auto rec=[&](auto&& self,F w,Basis C)->void{
      int l=64;for(auto& b:C)l=min(l,vpi(b));
      int k=vpi(w);
      if(k<l){
        if((p&&k!=j)||k<j||k>=stop)return;
        if(k>j||l>=j+8){
           bool valid=true;for(int i=1;i<8;i++)if(vpi(sub(act(i,w)-w))<=k)valid=false;if(!valid)return;
           if(k!=j||(p?sig(w,j)==0:pattern(h,t,sig(w,j))))all.push_back({w,C,k,n,p});
           return;
        }
      }
      if(l>=stop)return;
      int c=-1;for(int i=0;i<8;i++)if(vpi(C[i])==l){c=i;break;}
      F v=C[c];C[c]=sub(v+v);self(self,w,C);self(self,sub(w+v),C);
   };rec(rec,a,B);
 }
 Strata(int q,int j,Basis A):q(q),j(j),d(4+2*ord2(q)){
    Rows<8> R;
    for(auto v:A){
        F r{};
        for(int i=0;i<8;i++)r[i]=rem2(pairing(v,basis[i])*(high/q),high);
        R.push_back(r);
    }
    F a{};
    for(auto v:matrixker(R)){
        assert(tr(v)%q==0);
        if((tr(v)/q)%2){
            a=scalec(v,invodd(tr(v)/q,high));
            break;
        }
    }
    assert(rem2(tr(a),high)==q);
    R.push_back(F{2,1});
    layers(a,matrixker(R),1,0,true);
    for(auto [h,t,c]:signs){
       auto rows=R;
       for(int g=1;g<8;g++)if(h>>g&1)for(int j=0;j<8;j++){
          F r{};for(int i=0;i<8;i++)r[i]=autom[g][i][j];
          r[j]+=(t>>g&1)?1:-1;rows.push_back(r);
       }
       layers({},matrixker(rows),h,t,false);
    }
 }
 template<class Fnc>bool nodes(const Strat& s,Fnc call,int e0=0){
   int cost=4*(d+1-ord2(s.n))-2*s.k;
   F w{};
   for(int i=0;i<8;i++)w[i]=vpi(s.B[i])-s.k;
   auto rec=[&](auto&& self,int i,F a,int budget)->bool{
       if(i==8)return call(a);
       for(int l=0;budget>0;l++){
           if(!self(self,i+1,a,budget))return false;
           a=sub(a+s.B[i]);budget-=w[i]+4*ord2(l+1);
       }
       return true;
   };return rec(rec,0,s.a,cost-e0);
 }
};
constexpr int m16=1<<16;
F trtable[8];
void trprepare(){
  for(int i=0;i<8;i++)for(int j=0;j<8;j++)trtable[i][j]=tr(table[i][j]);
}
struct Fast{
 int n;F D[64],E[64];
 Fast(F x,int k,int n):n(n){
     F z=powK(quotient(x,k),6*m16-1);
     D[0]=x;
     for(int i=1;i<8;i++)D[i]=sub(act(i,x)-x);
     for(int j=1;j<8;j++){
        F b=multK(quotient(D[j],k),z,m16);
        for(int i=1;i<=j;i++)D[8*j+i]=multK(D[i],b,m16);
     }
     for(int j=0;j<8;j++)for(int i=(j?1:0);i<=(j?j:7);i++){
        int l=8*j+i;F e{};for(int b=0;b<8;b++)e=e+D[l][b]*trtable[b];E[l]=e;
     }
 }
 int term(int i,int j)const{
    ll t=inner_product(D[i].begin(),D[i].end(),E[j].begin(),ll(0),plus<ll>{},multiplies<ll>{});
    assert(!(n*t&1));return rem2(n*t/2,m16/2);
 }
 vector<int> get()const{
    vector<int> v;v.reserve(WW.size());
    for(auto& w:WW){
       int a=w[0]+(w.size()>=3?8*w[1]:0);
       int b=w.size()==1?0:w.back();
       if(w.size()==4)b=w[2]+8*w[3];
       v.push_back(term(a,b));
    }
    return v;
 }
};
using Vec=vector<int>;
struct exact{
 int d,mod;Strata S;
 Vec base;LatticeP L;
 exact(int e,int j,Basis A):d(2*e+4),mod(1<<d),S(1<<e,j,A),L(WW.size(),mod){}
 Vec witness(){
    auto v=base;auto& R=L.R;int n=base.size();
    for(int i=0;i<n;i++){
        if(v[i]%R[i][i]){
            Vec w(n);w[i]=mod/R[i][i];
            for(int a=i-1;a>=0;a--){
                ll s=0;for(int k=a+1;k<=i;k++)s-=ll(R[a][k])*w[k];
                assert(s%R[a][a]==0);
                w[a]=rem2(s/R[a][a],mod);
            }
            return w;
        }
        for(int j=i+1;j<n;j++)v[j]=rem2(v[j]-ll(v[i]/R[i][i])*R[i][j],mod);
    }
    return {};
 }
 int ntry=0;
 Vec value(const Strat& s,F a){
    auto v=Fast(a,s.k,s.n).get();
    if(s.target&&base.empty())base=v;
    if(s.target)for(int i=0;i<v.size();i++)v[i]=rem2(v[i]-base[i],mod);
    return v;
 }

 // Construct a prospective obstruction by triangular reduction.
 // Its proof is the last, exhaustive pass through the nodes.
 int test(){
    uint32_t r=1;
    for(const auto& s:S.all){
        L.apply(value(s,s.a),true);
        for(int u=0;u<4;u++){
            F x=s.a;
            for(int i=0;i<8;i++){
                r=r*1664525u+1013904223u;
                x=sub(x+scalec(s.B[i],r>>16));
            }
            L.apply(value(s,x),true);
        }
    }
    assert(!base.empty());
    while(true){
        auto z=witness();
        assert(!z.empty());
        auto eval=[&](const Vec& v){
            ll t=0;
            for(int i=0;i<int(z.size());i++)t+=ll(v[i])*z[i];
            return rem2(t,mod);
        };
        assert(eval(base));
        int failures=0,seen=0;
        for(const auto& s:S.all){
            bool good=S.nodes(s,[&](F a){
                ++seen;
                auto v=value(s,a);
                if(eval(v)){
                    L.apply(v,true);
                    ++failures;
                }
                return failures<200;
            });
            if(!good)break;
        }
        if(!failures)return seen;
    }
 }
};
#ifndef OCTFORTY_CORE
int main(){
    prepare();
    verifygens();
    getsigns();
    trprepare();
    masks=classes0(4);
    assert(masks.size()==8192);
    for(auto& [a,u]:masks)assert(u.size()==1);
    for(int j:{0,1,2,3}){
        auto C=classes(j,16);
        if(j%2)assert(C.empty());
        auto V=reduce(C,Data(j,16));
        auto W=lift(V,Data(j,32));
        auto Z=lift(W,Data(j,64));
        cout<<"j="<<j<<" classes at 16,32,64: "
            <<V.size()<<" "<<W.size()<<" "<<Z.size()<<endl;
        assert((j==2||W.empty())&&Z.empty());
    }
    // Corollary on a single mode at the last dyadic level.
    auto small=classes(2,4);
    assert(small.size()==32);
    set<F> values;
    for(F w:small)values.insert(residue(w,2));
    set<F> wanted={piK+one,piK+basis[6]+basis[7]};
    assert(values==wanted);
    auto A=orders(2,5);
    vector<Lattice> spans;
    for(auto& B:A){
        Lattice R(32);
        for(F b:B)for(int g=0;g<8;g++)R.add(act(g,b));
        spans.push_back(R);
    }
    int covers=0,nodes=0;
    for(int i=0;i<int(spans.size());i++){
        auto& R=spans[i];
        bool needed=true;
        for(int j=0;j<int(spans.size());j++)if(i!=j){
            auto& Y=spans[j];
            if(Y.length()<R.length()||(Y.length()==R.length()&&j>i))continue;
            bool smaller=true;
            for(F a:Y.a)if(!R.contains(a))smaller=false;
            if(smaller){needed=false;break;}
        }
        if(!needed)continue;
        ++covers;
        exact E(5,2,R.a);
        nodes+=E.test();
    }
    cout<<"minimal translate spans "<<covers
        <<", total nodes "<<nodes<<", survivors 0"<<endl;
}
#endif
