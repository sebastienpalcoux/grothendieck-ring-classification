// Multiple active columns, including 120. C++17 with assertions.
// Input from octmultihalfjoint. The output also drops the cases
// of octmultifourmasses, proved independently.
#define OCTMULTIHALFENTRY_INCLUDE
#include "octmultihalfentry.cc"
namespace quarter120::many{

struct Modes{
    int a[8]{},K[8]{},mask=0;
    vector<array<int,8>> W;
    Modes(const Spec&u){
       int j=0;for(int k:{25,26,27,46,48,50,52}){
           constexpr int ids[]={4,1,5,2,6,3,7};int l=ids[j++];
           assert(u[k]%16384==0);
           if((a[l]=u[k]/16384))mask|=1<<l;
       }
       for(int g=0;g<8;g++){
           K[g]=16*(g==0);
           for(int l=1;l<8;l++)K[g]-=sign(g,l)*a[l];
       }
    }
    void vectors(){
       for(int i=1;i<6561;i++){
          int u=i;array<int,8>w{};bool ok=true;
          for(int l=0;l<8;l++){w[l]=u%3-1;u/=3;}
          for(int l=1;l<8;l++)if(a[l]){
             int s=0;for(int g=0;g<8;g++)s+=w[g]*sign(l,g);
             if(s){ok=false;break;}
          }
          if(ok&&w>array<int,8>{})W.push_back(w);
       }
    }
};
// Restrictions from the stable vectors on the active entries.
using Q4=RowU<4>;
struct Pri{
    const Modes&m;
    array<int,4> l{},lim{};
    int h=0;
    Q4 a{};
    Tri<4> T{1024};
    int cnt=0,den=1,mask=0;
    int div[4]{};
    map<int,int> um;
    vector<Q4> values;
    Pri(const Modes&m,const Mat&c):m(m){
       for(int i=1;i<=7;i++)if(m.a[i]){
          int k=m.a[i];assert(k<=3);
          l[h]=i;lim[h]=8192*k*(4-k);++h;
       }
       assert(h==3||h==4);
       Coset L(c,2);
       for(int g=1;g<8;g++){
          Mat b{},bb{};for(int h=0;h<8;h++){b[h]=L.get(h,g);bb[h]=b[h]*b[h];}
          impose(b,2);impose(bb,1);
       }
       T.reduce();
    }
    void impose(const Mat& f,int d){
       for(auto&w:m.W){
          Q4 r[4]{};
          for(int j=0;j<h;j++){
             Z z{};for(int g=0;g<8;g++)z=z+f[g]*(w[g]*sign(g,l[j]));
             r[0][j]=d*z.a;r[1][j]=d*z.b;r[2][j]=d*z.c;r[3][j]=d*z.d;
          }
          for(auto&v:r)T.add(v);
       }
    }
    void search(int j,int nz=0){
       if(j<0){
           if(!nz)return;
           ++cnt;int q=0,b=0;
           for(int k=0;k<h;k++)if(a[k]){
               q|=1<<l[k];b+=a[k];div[k]=gcd(div[k],int(a[k]));
           }
           um[q]++;mask|=q;
           for(int g=0;g<8;g++){
              b=0;for(int k=0;k<h;k++)b+=sign(g,l[k])*a[k];
              den=max(den,512/gcd(b,512));
           }
           values.push_back(a);
           return;
       }
       int t=0;for(int k=j+1;k<h;k++)t-=T.A[j][k]*a[k];
       int u=T.A[j][j];if(t&(u-1))return;
       int d=1024/u,y=(t&1023)/u;
       if(!y){a[j]=0;search(j-1,nz);}
       int s=1<<nz,hi=isqrt(lim[j]/s);assert(s<=8);
       for(int k=j+1;k<h;k++)if(a[k]&&s*a[k]*a[k]>U(lim[k]))return;
       for(int v=y?y:d;v<=hi;v+=d){a[j]=v;search(j-1,nz+1);}
    }
};
// Permute the equations on the other coordinates so active entries come last.
constexpr int indices[7]={1,5,2,6,3,7,4};
constexpr int loc[8]={0,0,21,4,6,22,3,5};
struct RowMany{
    Key x;
    F u;int n,size,mask;
    Mat c;
};
struct Many{
    Stable& S;
    FSpace& R;
    G23 G;
    Bound B;

    Key x{};
    vector<RowMany> rows;
    int calls=0,L=50000;
    F u{};int by[7]{},ha[7]{};const Modes&m;Mat cs;
    Many(const Pri&p0,const Spec& spec, Stable& S,FSpace& R,const G23& g,const Basis&E):S(S),R(R),G(g),B(spec,G),m(p0.m){
        static const Project p;
        for(int h=0;h<2;h++)for(const auto& w:E){
            Eq e{};
            for(int j=0;j<7;j++)e[14+j]=pairing(p.H[h][j],w)*(M/256);
            G.add(e);
        }
        for(auto& r:R.R){
            Eq v[4]{};
            for(int j=0;j<7;j++){
                Z h{};
                for(int g=0;g<8;g++){
                    Z w{};
                    for(int l=0;l<4;l++)w=w+root[l]*D0[(g&4)+l][j];
                    h=h+w.shift(g)*(root[0]-root[2])*S.q0[g]*R.at(r,g);
                }
                U f=M/(512*q);
                v[0][14+j]=h.a*f;v[1][14+j]=h.b*f;v[2][14+j]=h.c*f;v[3][14+j]=h.d*f;
            }
            for(auto w:v)G.add(w);
        }

        auto map=[](int j){return j==4?19:j==5?20:(j>=6&&j<21)?j-2:j;};
        G23 L(M);
        for(auto&v:G.A){Eq w{};for(int j=0;j<23;j++)w[map(j)]=v[j];L.add(w);}
        L.reduce();G=L;
        cs=S.C;for(auto&y:cs)y=y.divide(11);

        for(auto&r:p0.values){
            int mask=0;
            for(int j=0;j<p0.h;j++){
               int l=p0.l[j];u[l]=r[j];
            }
            for(int j=0;j<7;j++){
                int l=indices[j];by[j]=u[l];ha[j]=map(loc[l]);if(by[j])mask|=1<<j;
            }
            assert(mask);
            bool ok=true;
            for(int i=19;i<23;i++){
               U w=0;for(int j=0;j<7;j++)if(by[j])w+=by[j]*G.A[i][ha[j]];
               if(w%M)ok=false;
            }
            if(ok)rec(6,mask);
        }
    }
    void rec(int j,int mask){
        if(++calls>L)return;
        if(j<0){
            Stable::Poly p{};copy(x.begin(),x.end(),p[0].begin());
            auto c=S.encode(p);
            int n=PS::sval(c[0]);
            if(n<2||n>=28||n!=PS::sval(c[4]))return;
            Mat f{};
            for(int g=0;g<8;g++)f[g]=c[g].strip(2)*S.q0[g];
            int m=PS::size(mask);

            for(int j=1;j<=5;j++)if(by[j]){
               int v=by[j];
               int X=S.a[off+X12+j]/(D/32);
               int k=this->m.a[indices[j]]*8;
               ll d=B.lim[14+j]-m*x[j]*x[j];
               ll z=B.lim[loc[indices[j]]]-m*v*v;
               ll y=32*k*X-m*v*x[j];
               if(d*z<y*y)return;
            }
            if(R.test(f)&&!S.apply(f,true))rows.push_back({x,u,n,PS::size(mask),mask,c});
            return;
        }
        const auto& r=G.A[12+j];
        U y=0;for(int l=0;l<7;l++)if(by[l])y-=by[l]*r[ha[l]];
        for(int h=j+1;h<7;h++)y-=r[12+h]*x[h];
        U d=r[12+j];if(y&(d-1))return;
        int delta=M/d,z=(y&(M-1))/d;
        if(!z){x[j]=0;rec(j-1,mask);}
        int m=mask|(1<<j),w=PS::size(m);
        for(int l=0;l<7;l++)if(by[l]&&w*by[l]*by[l]>B.lim[loc[indices[l]]])return;
        for(int h=j+1;h<7;h++)if(w*x[h]*x[h]>B.lim[14+h])return;
        int hi=isqrt(B.lim[14+j]/w),lo=PS::size(mask)<w?1:-hi;
        for(int t=lo+rem2(z-lo,delta);t<=hi;t+=delta)if(t){
            x[j]=t;rec(j-1,m);
        }
    }
};
// Vector of the zero, first and second moments at eight target positions.
constexpr int W=464;
using CodeX=RowU<W>;
struct Calc{
   int d,mod;
   array<int,8> k0;
   Tri<W> tr;
   const Many&t;
   Calc(const Many&t,int den):d(den),mod(2*d*d),tr(mod),t(t){
       for(int g=0;g<8;g++){
          assert(t.m.K[g]*d%16==0);
          k0[g]=t.m.K[g]*d/16;
       }
   }
   array<int,8> coeff(const F&u){
       array<int,8> r{};
       for(int g=0;g<8;g++){
          int a=0;for(int l=0;l<8;l++)a+=sign(g,l)*u[l];
          assert(a*d%512==0);r[g]=a*d/512;
       }
       return r;
   }
   void addr(CodeX&v,int ix,Z x,int m){v[ix]+=m*x.a;v[ix+1]+=m*x.b;v[ix+2]+=m*x.c;v[ix+3]+=m*x.d;}
   void add(CodeX&v,const array<int,8>&r,Coset&z,int g,int b){
       for(int a=0;a<8;a++)v[a]+=r[a^g]*b;
       int j=8;
       for(int h=1;h<8;h++){
          Z q=z.get(g,h),s=q*q;
          for(int a=0;a<8;a++){
             int u=r[a^g]*b;
             addr(v,j,q,2*u);addr(v,j+4,s,u);j+=8;
          }
       }
   }
   CodeX ag(const array<int,8>&r){
       CodeX v{};Coset z(t.cs,2);
       for(int g=0;g<8;g++)add(v,k0,z,g,r[g]);
       return v;
   }
   bool check(){
       CodeX goal=ag(k0);goal[0]-=d*d;
       Coset L(t.cs,2); for(int h=1;h<8;h++){Z w=L.get(0,h);addr(goal,8+64*(h-1)+4,w*w,-d*d);}
       for(auto&y:t.rows){
          auto a=coeff(y.u);
          Coset z(y.c,y.n);CodeX v{};
          for(int g=0;g<8;g++)add(v,a,z,g,a[g]);
          for(U&x:v){assert(x%(8/y.size)==0);x/=8/y.size;}
          tr.add(v);
       }
       return !tr.add(goal);
   }
};
// A necessary linear system at each individual off-induction row.
int mark(Many&A,int den){
    Calc D(A,den);
    map<F,bool> ok;
    for(auto&y:A.rows){
       auto a=D.coeff(y.u);Coset z(y.c,y.n);
       for(int g=0;g<8;g++){
          CodeX v{};D.add(v,a,z,g,1);D.tr.add(v);
       }
    }
    vector<RowMany> left;
    for(auto&y:A.rows){
       auto[i,f]=ok.try_emplace(y.u,true);
       if(f){
           auto a=D.coeff(y.u);
           for(int g=0;g<8;g++){
              auto r=a;for(int h=0;h<8;h++)r[h]=a[g^h];
              auto v=D.ag(r);
              for(int j=0;j<W;j++){
                 int t=v[j]&(D.mod-1);if(!t)continue;
                 auto&w=D.tr.A[j];
                 if(t%w[j]){i->second=false;break;}
                 int k=t/w[j];for(int h=j;h<W;h++)v[h]-=k*w[h];
              }
              if(!i->second)break;
           }
       }
       if(i->second)left.push_back(y);
    }
    A.rows.swap(left);return A.rows.size();
}
// Group rows by their active entries and impose the exact norms.
struct Sets{
   const Many&t;
   const Modes&m;
   struct Kind{
       F u;
       int step=16,max=0;
       vector<int> idx;
   };
   vector<Kind> list;
   F rem{};vector<int> take;
   int calls=0,count=0,success=0,lim=1000000;
   Sets(const Many&t):t(t),m(t.m){
      map<F,Kind> K;
      for(int i=0;i<int(t.rows.size());i++){
         auto&y=t.rows[i];auto&e=K[y.u];e.idx.push_back(i);e.step=min(e.step,y.size);
         for(int j=0;j<8;j++){
            assert(y.u[j]%32==0);
            e.u[j]=y.u[j]/32;
         }
      }
      for(auto&[u,k]:K)list.push_back(k);
      sort(list.begin(),list.end(),[](const Kind&x,const Kind&y){
          auto weight=[](auto&z){int n=0,u=0;for(int k:z.u)if(k){n++;u+=k*k;}return make_pair(n,u*z.step);};
          return weight(x)>weight(y);
      });
      for(int j=0;j<8;j++)rem[j]=8*m.a[j]*(4-m.a[j]);
      take.resize(list.size());
   }
   void rec(int j){
      if(++calls>lim)return;
      if(j==int(list.size())){
         if(rem!=F{})return;
         ++count;save();return;
      }
      auto&k=list[j];int upper=1000;
      for(int i=1;i<8;i++)if(k.u[i])upper=min(upper,rem[i]/(k.u[i]*k.u[i]));
      for(int n=0;n<=upper;n+=k.step){
         take[j]=n;
         rec(j+1);
         for(int i=1;i<8;i++)rem[i]-=k.step*k.u[i]*k.u[i];
         if(calls>lim)break;
      }
      for(int i=1;i<8;i++)rem[i]+=(take[j]+k.step)*k.u[i]*k.u[i];
   }
   virtual void save(){}
};
// Project the congruences to fixed integer combinations for the search.
template<int B=24> struct Filter:Sets{
   using Vec=RowU<B>;
   vector<Vec> data;
   Vec goal{};
   int mod;
   Calc D;
   map<pair<int,int>,vector<Vec>> cache;
   int opened=0,touched=0;
   static Vec encode(const CodeX&v){
       static const auto a=[](){
          array<Vec,W> z{};U x=9193;
          for(auto&u:z)for(int i=4;i<B;i++){x=x*1664525+1013904223;u[i]=x>>23;}
          return z;
       }();
       Vec out{};
       for(int i=0;i<W;i++)if(v[i])for(int j=4;j<B;j++)out[j]+=v[i]*a[i][j];
       return out;
   }
   Filter(const Many&t,int d):Sets(t),mod(2*d*d),D(t,d){
       CodeX target=D.ag(D.k0);target[0]-=d*d;
       Coset L(t.cs,2);for(int h=1;h<8;h++){Z w=L.get(0,h);D.addr(target,8+64*(h-1)+4,w*w,-d*d);}
       for(U&x:target)x=-x;
       goal=encode(target);
       for(int i=1;i<8;i++)if(m.a[i]){
          int j=0;while(indices[j]!=i)j++;
          int X=t.S.a[off+X12+j]/(quarter120::D/32);
          goal[ord(i)]=32*m.a[i]*8*X/128;
       }
       for(auto&y:t.rows){
          auto a=D.coeff(y.u);
          Coset z(y.c,y.n);CodeX v{};
          for(int g=0;g<8;g++)D.add(v,a,z,g,a[g]);
          for(U&x:v){assert(x%(8/y.size)==0);x/=8/y.size;}
          Vec out=encode(v);
          for(int j=0;j<7;j++)if(y.u[indices[j]]){
             int l=indices[j];int x=y.size*y.u[l]*y.x[j];assert(!(x%128));
             out[ord(l)]=x/128;
          }
          data.push_back(out);
       }
       for(auto&k:list)sort(k.idx.begin(),k.idx.end(),[&t](int a,int b){return t.rows[a].size<t.rows[b].size;});
   }
   int ord(int i)const{return __builtin_popcount(((1<<i)-1)&m.mask);}
   const vector<Vec>& gen(int i,int limit){
       auto[it,f]=cache.try_emplace({i,min(limit,8)});
       if(f){
          auto&k=list[i];auto&v=data[k.idx[0]];Tri<B> Z(mod);
          for(int j:k.idx){
             auto sz=t.rows[j].size;if(sz>limit)break;
             auto a=data[j];
             for(int u=0;u<B;u++)a[u]-=v[u]*(sz/k.step);
             Z.add(a);
          }
          for(int u=0;u<B;u++)if(Z.A[u][u]<U(mod))it->second.push_back(Z.A[u]);
       }
       return it->second;
   }
   bool possible(){
      Vec v=goal;
      Tri<B>T(mod);
      for(int i=0;i<int(list.size());i++)if(take[i]){
          auto&k=list[i];int q=take[i]/k.step;
          for(int u=0;u<B;u++)v[u]-=q*data[k.idx[0]][u];
          for(auto&a:gen(i,take[i]))T.add(a);
      }
      return !T.add(v);
   }
   void save()override{if(possible())++success;}
};
template<int B> RowU<B> encodeRow(const CodeX&v){
     static const auto a=[](){
          array<RowU<B>,W> z{};U x=38913;
          for(auto&u:z)for(int i=0;i<B;i++){x=x*1664525+1013904223;u[i]=x>>23;}
          return z;
     }();
     RowU<B> out{};
     for(int i=0;i<W;i++)if(v[i])for(int j=0;j<B;j++)out[j]+=v[i]*a[i][j];
     return out;
 }
// Choose row orbits with these multiplicities. Use an affine lattice
// of possible residual sums and Cauchy bounds at every step.
template<int B>struct DFS:Filter<B>{
 using C0=Filter<B>;using V=RowU<B>;
 using C0::list;using C0::t;using C0::mod;using C0::D;using C0::take;using C0::success;using C0::opened;using C0::touched;
 int nfit=0,depth=0,action=0,cap=800000,kept=0;
 long long trial=0;vector<int> choices;
 using C0::C0;
 struct State{
    Key c{},z{},p{};
    V v{};
 };
 State start(){
    State a;
    for(int j=0;j<7;j++){
        int l=indices[j];
        a.c[j]=t.B.lim[14+j]/64;
        if(!t.m.a[l])continue;
        a.z[j]=t.B.lim[loc[l]]/1024;
        a.p[j]=t.m.a[l]*(t.S.a[off+X12+j]/(quarter120::D/32));
    }
    a.v=this->goal;
    return a;
 }
 bool update(const State&a,State&b,int ix){
    auto&y=t.rows[ix];
    for(int j=0;j<7;j++){
       int l=indices[j];int x=y.x[j]/8,u=y.u[l]/32;assert(x*8==y.x[j]);
       b.c[j]=a.c[j]-x*x*y.size;if(b.c[j]<0)return false;
       b.z[j]=a.z[j]-u*u*y.size;
       b.p[j]=a.p[j]-u*x*y.size;
       if(b.z[j]*b.c[j]<b.p[j]*b.p[j])return false;
    }
    for(int i=0;i<B;i++)b.v[i]=(a.v[i]-this->data[ix][i])&(mod-1);
    return true;
 }
 struct Step{
    int k,off;
    V base{};Tri<B> T;
    Step(int m,int k):k(k),off(0),T(m){}
 };
 vector<Step> stack;
 bool contains(const Tri<B>&T,V v){
    for(int j=0;j<B;j++){
       int u=v[j]&(mod-1);if(!u)continue;
       auto&a=T.A[j];if(u%a[j])return false;
       u/=a[j];for(int i=j+1;i<B;i++)v[i]-=u*a[i];
    }
    return true;
 }
 virtual void finish(const State&x){++nfit;}
 bool search(int j,int rem,int first,const State&a){
    if(++trial>cap)return true;
    if(j==int(stack.size())){
       if(a.v==V{})finish(a);
       return kept;
    }
    auto&z=stack[j];auto&k=list[z.k];
    if(!rem)rem=take[z.k];
    V v=a.v;for(int l=0;l<B;l++)v[l]-=z.base[l]+this->data[k.idx[0]][l]*(rem/k.step);
    if(!contains(z.T,v))return false;
    for(int l=first;l<int(k.idx.size());l++){
       int i=k.idx[l],s=t.rows[i].size;if(s>rem)break;
       State b;if(!update(a,b,i))continue;
       choices.push_back(i);
       bool keep=(s==rem?search(j+1,0,0,b):search(j,rem-s,l,b));choices.pop_back();
       if(keep)return true;
    }
    return false;
 }
 void save()override{
    if(kept||trial>cap)return;
    if(!this->possible())return;
    ++opened;++success;
    vector<pair<double,int>> order;
    for(int i=0;i<int(list.size());i++)if(take[i]){
       auto&k=list[i];double x=1;
       for(int j=0;j<take[i]/k.step;j++)x=x*(k.idx.size()+j)/(j+1);
       order.emplace_back(x,i);
    }
    sort(order.rbegin(),order.rend());stack.clear();
    V v{};Tri<B> T(mod);
    for(auto[x,i]:order){
       auto&z=stack.emplace_back(mod,i);z.base=v;
       for(auto&a:Filter<B>::gen(i,take[i]))T.add(a);
       z.T=T;
       for(int l=0;l<B;l++)v[l]+=this->data[list[i].idx[0]][l]*(take[i]/list[i].step);
    }
    reverse(stack.begin(),stack.end());search(0,0,0,start());
 }
};
template<int B>struct Exact:DFS<B>{
    using E0=DFS<B>;
    using E0::D;using E0::choices;using E0::mod;using E0::t;using E0::nfit;using E0::kept;
    using V=RowU<B>;
    vector<vector<V>> col,rhs;
    int feasible=0,pass=0,calc=0;
    Exact(const Many&t,int d):E0(t,d){
       for(auto&y:t.rows){
          auto r=D.coeff(y.u);Coset z(y.c,y.n);
          vector<V>w,u;
          Tri<B> S(mod),T(mod);
          for(int g=0;g<8;g++){
             CodeX x{};D.add(x,r,z,g,1);V tmp=encodeRow<B>(x);if(S.add(tmp))w.push_back(tmp);
             auto rp=r;for(int j=0;j<8;j++)rp[j]=r[j^g];
             tmp=encodeRow<B>(D.ag(rp));if(T.add(tmp))u.push_back(tmp);
          }
          col.push_back(w);rhs.push_back(u);
       }
    }
    bool row(){
       Tri<B>T(mod);
       for(int i:choices)for(auto&x:col[i])T.add(x);
       for(int i:choices)for(auto&x:rhs[i])if(T.add(x))return false;
       return true;
    }
    void finish(const typename E0::State&a) override {
        ++nfit;
        if(!row())return;
        ++feasible;
        for(int i:choices){
           auto&y=t.rows[i];
           if(y.u[7])assert(y.n==2);
        }
    }
};
// The sign character after removing the valuation at three.
void characters(const Basis&E){
    F v{};int code=165/2;
    for(int i=7;i>=0;i--){v[i]=code%3;code/=3;}
    for(int g=0;g<8;g++)assert(mododd(sign(1,g)*act(g,v)-sign(7,g)*v,3)==F{});
    for(auto&[z,k]:op(E,255,2).zs)assert(colour(z,2).code==165);
    for(auto&[z,k]:op(E,254,2).zs)assert(colour(z,2).code==164);
}
struct Counts{int lifts=0,rows=0,valid=0,fit=0,live=0,all=0;};
void verify(istream&in,ostream&out){
    prepare();six120::C.init();Vac v(32,Basis{},Gram(32,Basis{},{}),3);
    Entry r;map<int,Modes> profiles;map<int,G23> matrices;
    auto O=basefour::orders(5,2);
    Counts counts[3];set<Basis> tested;
    int total=0,left=0;set<int> projections,orders;set<Basis>E;
    while(r.read(in)){
       ++total;if(r.u[26])continue;
       if(!r.u[52]||(r.u[27]==32768&&r.u[46]==32768&&!r.u[50])){
           r.write(out);++left;projections.insert(r.position);orders.insert(r.id);E.insert(r.E);continue;
       }
       assert(r.u[27]==16384&&r.u[52]==32768&&!r.u[48]&&!r.u[25]);
       int j=r.u[46]/16384;
       assert(j>=1&&j<=3&&r.u[46]==16384*j&&r.u[50]==(j==3?0:32768));
       Counts& c=counts[j-1];++c.lifts;
       auto[it,f]=profiles.try_emplace(j,r.u);auto&m=it->second;
       if(f)m.vectors();
       Stable S(r.u,2,v);Mat b=S.C;for(auto&z:b)z=z.divide(11);
       Pri P(m,b);P.search(P.h-1);
       FSpace H(5,S);assert(H.lambda()&&H.gamma());
       if(!matrices.count(r.id))matrices.emplace(r.id,common(O.at(r.id)));
       Many A(P,r.u,S,H,matrices.at(r.id),r.E);assert(A.calls<=A.L);
       c.rows+=A.rows.size();int d=(j==3?8:16);
       Calc D(A,d);
       for(auto&y:A.rows)D.coeff(y.u);
       if(j==2){assert(!D.check());continue;}
       if(j==3&&tested.insert(r.E).second)characters(r.E);
       for(int l=0;l<10;l++){int sz=A.rows.size();if(mark(A,d)==sz)break;}
       c.valid+=A.rows.size();
       Exact<32> V(A,d);V.cap=12000000;V.lim=10000000;V.rec(0);
       assert(V.calls<=V.lim&&V.trial<=V.cap);
       c.fit+=V.nfit;c.live+=V.feasible;c.all+=int(V.feasible>0);
       if(j==1)assert(V.feasible==0);
    }
    assert(in.eof()&&out);
    for(auto c:counts)cout<<"Count "<<c.lifts<<" "<<c.rows<<" "<<c.valid<<" "<<c.fit<<" "<<c.live<<" "<<c.all<<endl;
    cout<<"Input "<<total<<" "<<tested.size()<<endl;
    cout<<"Left "<<left<<" "<<projections.size()<<" "<<orders.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIMIXED_INCLUDE
int main(int argc,char**argv){
   assert(argc==3);
   ifstream input(argv[1]);ofstream output(argv[2]);assert(input&&output);
   quarter120::many::verify(input,output);
}
#endif
