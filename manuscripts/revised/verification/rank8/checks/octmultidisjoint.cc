// Second support of the disjoint pair 2,3. C++17 with assertions.
// Arguments are the catalog, the l=3 records and the output stream.
#define OCTMULTISCALAR_INCLUDE
#include "octmultiscalar.cc"
namespace disjoint120{
using namespace partial120;
// List the stabilizer masks and the first seven coordinates.
struct BaseS {
  int i,j,q;
  vector<vector<int>> masks;
  explicit BaseS(int l):i(2),j(l),q(l==3?4:l==6?3:5),masks(9){
     masks[1].push_back(1<<j);
     for(int g=1;g<8;g++)if(g!=j)masks[2].push_back((1<<j)|(1<<g));
     for(int h=1;h<8;h++){
        int m=0;for(int g=1;g<8;g++)if(sign(h,g^j)>0)m|=1<<g;
        masks[4].push_back(m);
     }
     masks[8].push_back(254);
  }
};
struct AllRows{
   int b=1,s,h,mx;
   F x{},bounds{};
   BaseS a;
   System B;
   long long n=0,r=0,nn=0;
   static constexpr int m=System::m;
   using Tri21=Tri<21>;
   Tri21 T{m};
   array<ll,20> vals{};
   AllRows(const System&Z,int l,int mx):mx(mx),a(l),B(Z){}
   vector<array<int,12>> rows;
  void test(int x1,int t,int k){
       h=k;s=t;b=x1;
       auto u=B;
       for(int i=0;i<7;i++){
           if(!(h>>label[i]&1))for(int j=0;j<3;j++)u.vanish(i+7*j);
           bounds[i]=isqrt((i==6?4608:(i==2||i==a.q?4096:8192))/s);
       }
       u.vanish(16);
       Tri21 R(m);
       for(auto v:u.T.A){
           System::Row w{};int k=0;
           for(int i=7;i<21;i++)if(i!=a.q+14)w[k++]=v[i];
           assert(k==13);for(int i=0;i<7;i++)w[19-i]=v[i];
           w[20]=v[a.q+14];R.add(w);
       }
       R.reduce();T=R;
       if(64*b%int(m/T.A[20][20])==0)rec(0);
   }
   void rec(int i){
      if(i==7){
         r++;
         auto p=local_row(x);int k=PS::sval(p[0]);
         if(k>=20||k>=4*(4+ord2(b))||k!=PS::sval(p[4]))return;
         n++;vals[k]++;
         int u=0;
         for(int g=0;g<8;g++){
            F v=x;bool fixed=true;
            for(int j=0;j<7;j++)if(sign(label[j]^a.j,g)<0){
                v[j]=-v[j];if(v[j])fixed=false;
            }
            if(v<x)return;
            if(fixed)++u;
         }
         assert(u*s>=8);
         array<int,12> r{s,b,h,k};for(int j=0;j<7;j++)r[4+j]=x[j];
         if(x[a.q]*x[a.q]*s>(8-s*b*b)*512) return;
         for(auto v:p)if(!(four120::Pair::shrink(v,k)-four120::Pair::shrink(p[0],k)).div(2))return;
         rows.push_back(r);
         return;
      }
      auto&t=T.A[19-i];U y=U(-64*b)*t[20];
      for(int k=0;k<i;k++)y-=t[19-k]*U(x[k]);
      y&=m-1;int q=t[19-i];if(y%q)return;
      int d=m/q,lim=bounds[i],u=-lim+rem2(int(y/q)+lim,d);
      for(x[i]=u;x[i]<=lim;x[i]+=d){
         if(i==2&&s*x[i]*x[i]>4096-8*mx*mx)continue;
         rec(i+1);
      }
   }
  vector<array<int,12>> all(){
     for(int s:{1,2,4,8})for(int b=1;b*b*s<=8;b++)
         for(int m:a.masks[s])test(b,s,m);
     sort(rows.begin(),rows.end());
     rows.erase(unique(rows.begin(),rows.end()),rows.end());
     return rows;
  }
};
// Complete the norm eight by pairs of halves.
struct Support{
  int q,l,mx;
  vector<array<int,12>> R;
  unordered_map<KeyX,vector<array<int,4>>,HashX> W;
  vector<int> chosen;
  set<int> used;
  struct Side{
     int s,w,i;
     F sq;KeyX k;
  };
  vector<Side> X;

  void rec(int i,int w,KeyX k,F sq){
     if(!(w&1)){

        if(w==4){
           array<int,4> t{};for(int j=0;j<int(chosen.size());j++)t[j]=chosen[j]+1;
           k.c&=63ULL*bytes;W[k].push_back(t);
        }
     }
     if(w==4)return;
     for(int j=i;j<int(X.size());j++){
         auto&v=X[j];if(w+v.w>4)break;
         auto u=sq+v.sq;
         bool ok=true;for(int h=0;h<7;h++)if(u[h]>(h==2?4096-8*mx*mx:h==q?4096:h==6?4608:8192))ok=false;
         if(ok){chosen.push_back(v.i);rec(j,w+v.w,k+v.k,u);chosen.pop_back();}
     }
  }
  vector<array<int,8>> sols;
  void add(const array<int,8>&v){
      sols.push_back(v);for(int i:v)if(i)used.insert(i-1);
  }
  Support(int l,int mx,const System&u,set<int> target):l(l),q(l==3?4:l==6?3:5),mx(mx){
      R=AllRows(u,l,mx).all();
      for(int i=0;i<int(R.size());i++){
          auto&r=R[i];int s=r[0],b=r[1],n=r[3];F x{},sq{};
          for(int j=0;j<7;j++){x[j]=r[4+j];sq[j]=s*x[j]*x[j];}
          KeyX a{fingerprint(x,l,0,b,n,s)&(63ULL*bytes),s*b*x[q]};
          int w=s*b*b;
          if(w==8){
             if(!a.c&&target.count(a.x))add({i+1});
          }else X.push_back({s,w,i,sq,a});
      }
      sort(X.begin(),X.end(),[](auto&a,auto&b){return a.w<b.w;});
      rec(0,0,{},{});
      for(auto&[k,A]:W)for(int v:target){
          auto x=KeyX{0,v}-k;x.c&=63ULL*bytes;
          auto it=W.find(x);if(it==W.end())continue;
          for(auto a:A)for(auto b:it->second){
             if(a>b)continue;
             array<int,8> r{};int n=0;
             for(auto h:{a,b})for(int j:h)if(j)r[n++]=j;
             sort(r.begin(),r.begin()+n);
             add(r);
          }
      }
      sort(sols.begin(),sols.end());sols.erase(unique(sols.begin(),sols.end()),sols.end());

  }
};
// Lower coordinates and five Gram matrices.
using R7=array<int,7>;
struct SideGrid{
   int q,l,s,b,m;
   static constexpr int mod=System::m;
   System u;
   four120::Tri<21> T{mod};
   array<int,21> vars{},id{};
   int k=0;
   SideGrid(const System&v,Tag t,int l):q(l==3?4:l==6?3:5),l(l),s(t[0]),b(t[2]),m(t[3]),u(v){
      for(int i=0;i<7;i++)if(!(m>>label[i]&1))for(int j=0;j<3;j++)u.vanish(i+7*j);
      auto add=[&](int j){vars[k]=j;id[j]=k++;};
      for(int j:{13,7,8,9,q+7,14,15})add(j);
      int h=k;
      for(int j=7;j<14;j++)if(j!=13&&j!=7&&j!=8&&j!=9&&j!=q+7)add(j);
      for(int j=16;j<21;j++)add(j);
      for(int j=0;j<7;j++)add(j);
      assert(k==21);
      k=h;
      for(auto&r:u.T.A){
          System::Row v{};for(int i=0;i<21;i++)v[i]=r[vars[i]];T.add(v);
      }
      T.reduce();
   }
   array<int,7> diag(){
       array<int,7> d{};
       for(int j=0;j<k;j++)d[j]=mod/T.A[j][j];
       return d;
   }
};
struct SideFilter {
   SideGrid G;
   int n,q,s;
   F x{},z{},h{};
   array<int,21> vars{};
   array<int,7> lim;
   vector<array<int,7>> rows;
   SideFilter(const System&u,const array<int,12>&r):G(u,Tag{r[0],0,r[1],r[2],r[3]},3),n(r[3]),q(G.q),s(G.s){
      for(int j=0;j<8;j++)x[j]=r[4+j];
      h[2]=0;h[q]=64*G.b;
      for(int i=0;i<7;i++){
         vars[G.id[i]]=x[i];vars[G.id[14+i]]=h[i];
      }
      for(int i=0;i<G.k;i++){
          int j=G.vars[i];
          lim[i]=isqrt((j==13?8192:j<14?(j==9||j==7+q?16384:24576):32768)/s);
      }
      rec(G.k-1);
   }
   void rec(int j){
      if(j==4){
         F u{};u[0]=h[0];u[1]=h[1];
         auto v=local_row(u);
         if(PS::sval(v[0])<=n||PS::sval(v[4])<=n)return;
      }
      if(j<0){
         auto v=local_row(z);
         if(PS::sval(v[0])<=n||PS::sval(v[4])<=n)return;
         rows.push_back({z[6],z[0],z[1],z[2],z[q],h[0],h[1]});return;
      }
      auto&r=G.T.A[j];U t=0;
      for(int i=j+1;i<21;i++)t-=r[i]*vars[i];
      t&=G.mod-1;if(t%r[j])return;
      int step=G.mod/r[j],p=lim[j];
      for(int l=-p+rem2(int(t/r[j])+p,step);l<=p;l+=step){
           vars[j]=l;
           int i=G.vars[j];if(i==9&&l)continue;if(i==11&&s*G.b*G.b==8&&l!=0&&abs(l)!=32*G.b)continue;if(i<14)z[i-7]=l;else h[i-14]=l;
           rec(j-1);
      }
   }
};
using Mat3=adj120::Mat3;
struct Gram{
   array<Mat3,5> g;
   Gram(const LowRecord&r,const Signed&a,int q){
       constexpr int k[]={12,13,3,5,4,6};
       for(int h=0;h<4;h++){
          int i=h==3?q:h;
          ll B=r.p[k[i]]/2048,A=32-B,X=a.xy[i],Y=a.xy[i+6];
          g[h]={8*(32*A-X*X),32*(32*B-Y*Y),128*A*B,-16*X*Y,32*B*X,-64*A*Y};
       }
       ll v=r.p[9]/2048,t=(32+v)/2,x=r.p[8]/2048;
       g[4]={4*32*(t+x)-8*x*x,8*(1024-v*v),0,8*x*(32-v),0,0};
   }
   bool sub(const SideFilter&z,const R7&y){
       int q=z.q,s=z.s;auto&x=z.x;
       g[3].sub(s,x[q],y[4],z.h[q]);if(!g[3].psd())return false;
       g[2].sub(s,x[2],y[3],0);if(!g[2].psd())return false;
       g[0].sub(s,x[0],y[1],y[5]);if(!g[0].psd())return false;
       g[1].sub(s,x[1],y[2],y[6]);if(!g[1].psd())return false;
       g[4].sub(s,x[6],y[0],0);return g[4].psd();
   }
};
// Three rotations on the second support.
using Row=array<int,12>;
struct Trial{
   F x{},z{},u{};
   int s,b,m,n;
   Trial(const Row&a,const R7&y):s(a[0]),b(a[1]),m(a[2]),n(a[3]){
      for(int i=0;i<7;i++)x[i]=a[i+4];
      z[0]=y[1];z[1]=y[2];z[2]=y[3];z[4]=y[4];z[6]=y[0];
      u[0]=y[5];u[1]=y[6];u[4]=64*b;
   }
};

vector<int> reprs(int m,bool paired=false){
   bool seen[256]{};vector<int> id;
   // At precision 16 visit g and g+2 consecutively before taking a transversal.
   const int order[8]={0,2,1,3,4,6,5,7};
   for(int j=0;j<8;j++){
      int g=paired?order[j]:j;
      int u=0;for(int i=1;i<8;i++)if((m>>i&1)&&sign(i^3,g)<0)u|=1<<i;
      if(!seen[u]){id.push_back(g);seen[u]=true;}
   }
   return id;
}
struct BTest{
   constexpr static Hash mask=63*bytes;
   static Hash add(Hash x,Hash y){return (x+y)&mask;}
   static Hash sub(Hash x,Hash y){return (x+64*bytes-y)&mask;}
   static Hash sum(F x,F z,const Trial*t,const LowRecord*r=nullptr){
      int n=t?t->n:0;
      auto id=t?reprs(t->m):vector<int>{0,2,4,6};if(t)assert(int(id.size())==t->s);
      int w[8]{};
      Mat p=local_row(x),b[3],ib[3],d[3];b[0]=local_row(z);
      for(int g=0;g<8;g++){
         p[g]=four120::Pair::shrink(p[g],n);
         int h=sign(g,1),j=sign(g,5);
         int a4,a8;
         if(t){
            a4=h*t->u[0]+j*t->u[1];assert(!(a4%4));a4/=4;
            a8=16*sign(g,3)*t->b;
         }else{
            a4=16*(1+sign(g,4))+h*(16-r->p[12]/2048)+j*(16-r->p[13]/2048);
            a8=16*(8*(g==0)-sign(g,2)-sign(g,3));
         }
         b[1][g]=Z{U(a4)};b[2][g]=Z{U(a8)};
         for(auto&q:b){
            q[g]=four120::Pair::shrink(q[g],n);
            if(!t)assert(q[g].div(2));
         }
      }
      for(int g:id){
          w[g]=t?t->b*t->b:g==0?18:2;
          Z h=p[g].inv();
          for(int i=0;i<3;i++){
              ib[i][g]=h*h.bar()*b[i][g].bar();
              int l=1<<i;d[i][g]=p[g^l]*h-Z{U(sign(l,4))};
          }
      }
      static const auto matrix=[](){
          array<array<U,8>,480>M{};U v=778888U;
          for(auto&q:M)for(auto&x:q){v=v*1664525+1013904223;x=v>>26;}return M;
      }();
      array<U,8>code{};
      int k=0;
      for(int j=0;j<3;j++)for(int i=0;i<8;i++){
          Z a[5]{};
          for(int g:id){
             Z u=b[j][g^i]*ib[j][g],v=u*U(w[g]);
             if(!u.div(2))return ~Hash(0);
             a[0]=a[0]+v;a[1]=a[1]+v*u;
             for(int h=0;h<3;h++)a[2+h]=a[2+h]+v*d[h][g];
          }
          for(int l=0;l<5;l++){
             Z q=a[l]*U(l==1?1:2);
             for(U c:{q.a,q.b,q.c,q.d}){
                auto&v=matrix[k++];
                if(c&63)for(int h=0;h<8;h++)code[h]+=c*v[h];
             }
          }
      }
      Hash p1=0;for(auto&x:code)p1=256*p1+(x&63);return p1;
   }
   static Hash goal(const LowRecord&r,const Signed&a){
      F x=mirror120::column(r,a),z{};
      for(int i=0;i<6;i++)z[i]=2*a.xy[i+6];
      z[6]=r.p[9]/2048;z[7]=32;
      Hash h=sum(x,z,nullptr,&r);assert(h!=~Hash(0));return sub(0,h);
   }
};
struct Preliminary:Support{
   struct Match{
      Hash val=0;R7 y;
   };
   struct Cluster{
      SideFilter f;vector<Match> V;vector<int> valid;bool ok=false;
      Cluster(const System&u,const Row&x):f(u,x){
        for(auto&y:f.rows)V.push_back({~Hash(0)-1,y});
      }
      void update(const Gram&G,const Row&x){
          valid.clear();
          for(int i=0;i<int(V.size());i++){
             auto&a=V[i];if(a.val==~Hash(0))continue;
             Gram g=G;if(!g.sub(f,a.y))continue;
             if(a.val==~Hash(0)-1){
                Trial t(x,a.y);
                a.val=BTest::sum(t.x,t.z,&t);
             }
             if(a.val!=~Hash(0))valid.push_back(i);
          }
          sort(valid.begin(),valid.end(),[&](int i,int j){return V[i].val<V[j].val;});
      }
   };
   vector<Cluster*> T;
   vector<array<int,4>> lines;
   vector<Cluster> P;
   Preliminary(int mx,const System&u):Support(3,mx,u,{0}),T(R.size()+1){
      P.reserve(used.size());
      set<int> included;
      for(auto&v:sols){
         F z{};int k=0;
         for(int j:v)if(j){k++;auto&a=R[j-1];for(int i=0;i<7;i++)z[i]+=a[0]*a[i+4]*a[i+4];}
         if(*max_element(z.begin(),z.end())>8192||z[6]>4608||z[4]>4096||z[2]>4096-8*mx*mx)continue;
         assert(k<=4);
         array<int,4> a{};
         for(int j=0;j<k;j++){a[j]=v[j];included.insert(v[j]);}
         lines.push_back(a);
      }
      for(int j:included){P.emplace_back(u,R[j-1]);T[j]=&P.back();}
   }

   bool complete(Gram &g,int*k,int n,Hash h){
       auto&t=*T[*k];int m=0;
       if(n==1){
          auto it=lower_bound(t.valid.begin(),t.valid.end(),h,[&](int i,Hash v){return t.V[i].val<v;});
          m=it-t.valid.begin();
       }
       for(int j=m;j<int(t.valid.size());j++){
          auto&v=t.V[t.valid[j]];
          if(n==1&&v.val!=h)break;
          Gram f=g;if(!f.sub(t.f,v.y))continue;
          if(n==1||complete(f,k+1,n-1,BTest::sub(h,v.val)))return true;
       }
       return false;
   }
};
// Mixed moments and the required coefficient at five.
using Style=array<int,4>;
using VecB=array<uint8_t,81>;
using Nums=array<F,8>;

VecB diffB(VecB x,const VecB&y){for(int i=0;i<81;i++)x[i]=(x[i]-y[i])&63;return x;}
int sign_code(int m,int n){
    int s=six120::C.masks[m].sig^((n&1)?six120::C.sigpi:0);
    int k=0;
    for(int i=1;i<8;i++){int u=0;for(int g=0;g<8;g++)if(sign(g,i)<0)u|=1<<g;if(u==s||u==(s^255))k=i;}
    return k+((m&2)<<2);
}
struct BG{
   struct Term{
       Nums z{},d{};int code,J;Hash v=0;
   };
   static Hash HM(F r,int s,int b,int n,int q){
      auto&x=section120::find_entry(r,n,q);
      assert(x.good);
      auto a=section120::moments([&](int i,int j){
              auto t=radical(times2(x.d[i],x.d[j],i==j?64:32));
              int v=s*b*b*t[0];assert(v%4==0);return make_pair(v/4,0);
      });
      static const auto M=[](){
          array<array<U,8>,35>L{};U w=47860;
          for(auto&v:L)for(auto&y:v){w=w*1664525U+1013904223;y=w>>26;}return L;
      }();
      array<U,8>C{};for(int i=0;i<35;i++)for(int j=0;j<8;j++)C[j]+=a[i]*M[i][j]*((i>=7&&i<14)?1:2);
      Hash h=0;for(auto u:C)h=256*h+(u&63);return h;
   }
   Basis W;
   map<Style,vector<Term>> T;
   using Items=map<VecB,set<int>>;
   map<Row,Items> L;
   BG(const Basis&E):W(doubled(E)){}
   const vector<Term>& get(Style t){
       auto[it,f]=T.try_emplace(t);auto&v=it->second;if(!f)return v;
       auto[s,b,m,n]=t;
       assert(!m||s>=2);
       auto R=kernel(W,m?m:255);
       for(int i=0;i<n;i++)cut(R);
       Slice S=m?Slice(R,n):induction(W);
       int q=m&&(s==2||(s==4&&m==204))?32:16;
       if(q==32)for(int&i:S.v)i-=4;
       F a=power(half(prod(act(1,rho),invrho)),n,64);
       F y=power(rho,n,64);
       S.each([&](F z){
          z=residue(z,q);
          if(!six120::C.good(residue(z,16),n,!m))return false;
          auto p=second120::profile(residue(z,16),n,!m);assert(p);
          if(!m)assert(!p->first&&residue(z,2)==::one);
          Term h{};
          h.code=m?sign_code(p->first,n):0;
          if(s==8&&h.code>=8)return false;
          h.J=(m?s*b:8)*radical(times2(z,y,64))[6]&63;
          h.v=m?HM(z,s,b,n,q):0;
          if(s==8&&m&&h.v)return false;
          auto u=power(z,383,64);assert(times2(u,z,64)==::one);
          F d=residue(times2(times2(a,act(1,z),64),u,64)-::one,64);
          for(int g=0;g<8;g++){h.z[g]=residue(act(g,z),64);h.d[g]=residue(act(g,d),64);}
          v.push_back(h);return false;
       });
       return v;
   }
   const Items& items(const Row&x){
       auto[it,f]=L.try_emplace(x);auto&v=it->second;if(!f)return v;
       int s=x[0],b=x[1],m=x[2],n=x[3];F X{};for(int i=0;i<8;i++)X[i]=x[4+i];
       auto c=local_row(X);
       bool paired=m&&s>=4&&m!=204;
       auto id=m?reprs(m,paired):vector<int>{0,2,4,6};
       if(m)assert(int(id.size())==s);
       if(paired)for(int g:id)
           assert(find(id.begin(),id.end(),g^2)!=id.end());
       Nums inv{};
       F ratio=residue(four120::Space::cv(Z{1,1,1,1}),128);
       for(int g:id){
          auto z=four120::Pair::shrink(c[g],n);
          auto a=half(times2(ratio,residue(act(g,rho),128),128));
          auto t=power(a,n%4,64);
          auto h=half(power(residue(act(g,rho),128),4,128));
          auto k=times2(t,power(h,n/4,64),64);
          inv[g]=times2(four120::Space::cv(z.inv()),k,64);
       }
       for(auto&z:get({s,b,m,n})){
          bool good=true;VecB p{};
          for(int g:id){
             F a=times2(z.z[g],inv[g],64);
             if(residue(a,2)!=::one){good=false;break;}
             assert(residue(z.d[g],2)==F{});
             F h=times2(a,a,64);
             int w=m?b*b:-(16*(!g)+2);
             for(int j=0;j<8;j++){
                p[j]+=(w+32*(!m&&!g))*h[j];
                p[j+8]+=2*w*a[j];
             }
             for(int i=0;i<8;i++)for(int j=1;j<8;j++)p[16+7*i+j-1]+=2*w*z.d[g][i]*a[j];
          }
          if(!good)continue;
          int q=m?(s==2||(s==4&&m==204)?32:16):2;
          for(int k=1;k<q;k+=2){
             VecB a{};
             for(int i=0;i<72;i++)a[i]=(p[i]*k*(i<8?k:1))&63;
             for(int i=0;i<8;i++)a[i+72]=(z.v>>(8*i))&63;
             a[80]=k*z.J&63;
             v[a].insert(z.code);
          }
       }
       return v;
   }
   const Items& goal(const LowRecord&r,const Signed&a){
      F x=mirror120::column(r,a);Row z{};for(int i=0;i<8;i++)z[4+i]=x[i];return items(z);
   }
   bool ok(const Items&G,vector<const Items*>w){
      sort(w.begin(),w.end(),[](auto*a,auto*b){return a->size()<b->size();});
      if(w.front()->empty())return false;
      for(auto&[g,t]:G)if(rec(g,w,0,false))return true;
      return false;
   }
   bool rec(VecB g,const vector<const Items*>&w,int i,bool found){
      auto&r=*w[i];
      if(i+1==int(w.size())){
          auto it=r.find(g);return it!=r.end()&&(found||*it->second.begin()<8);
      }
      for(auto&[k,v]:r)if(rec(diffB(g,k),w,i+1,found||*v.begin()<8))return true;
      return false;
   }
};
struct Check:Preliminary{
   BG&Z;
   Check(int mx,const System&u,BG&z):Preliminary(mx,u),Z(z){}
   int test(const LowRecord&r,const Signed&a){
      // At least 128 of the squared norm at five is already used.
      Gram g(r,a,4);int bound=int(g.g[4].xx)-128;
      Hash goal=BTest::goal(r,a);
      auto&L=Z.goal(r,a);
      vector<bool> seen(T.size());
      int level=0;
      for(auto v:lines){
         int k=0,s=0;
         for(int i:v)if(i){
            auto&x=R[i-1];s+=x[0]*x[10]*x[10];++k;
         }
         if(s>bound)continue;
         for(int i:v)if(i){
            if(!seen[i]){T[i]->update(g,R[i-1]);seen[i]=true;}
            if(T[i]->valid.empty()){k=0;break;}
         }
         if(!k)continue;
         level=max(level,1);
         sort(v.begin(),v.begin()+k,[&](int i,int j){return T[i]->valid.size()<T[j]->valid.size();});
         if(!complete(g,v.data(),k,goal))continue;
         level=2;
         if(k==1&&R[v[0]-1][0]==8&&R[v[0]-1][3]>=8)return 3;
         vector<const BG::Items*> M;
         for(int i:v)if(i)M.push_back(&Z.items(R[i-1]));
         if(Z.ok(L,M))return 3;
      }
      return level;
   }
};
void run(const char*catalogue,const char*file,const char*dst){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(catalogue);auto O=basefour::orders(5,0);
   map<tuple<int,int,F>,vector<int>> groups;
   Clip C;vector<Signed> lifts;
   ifstream f(file,ios::binary);assert(f);
   Signed a;
   while(a.read(f)){
      auto&r=L.at(a.pos-1);auto&p=r.p;assert(other(p)==3);
      if(p[8]!=-14*2048||p[9]!=24*2048){lifts.push_back(a);continue;}
      assert(a.xy[10]==0||abs(a.xy[10])==16);
      int e=C.tighten(r,a,3);
      F x{3,p[10],p[11],p[12]>0,p[13]>0,p[9]==D,
         ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
      assert(!a.xy[4]&&a.xy[8]==-16&&p[12]<=49152&&p[13]<=49152);
      groups[{r.id,e,x}].push_back(int(lifts.size()));
      lifts.push_back(a);
   }
   assert(f.eof()&&lifts.size()==16938);
   map<int,BG> tables;
   vector<int> keep(lifts.size(),1);int stage[4]{};
   for(auto&[key,J]:groups){
      auto [id,e,x]=key;int mx=x[1]/2048;
      auto&E=C.E.at(e);auto&r=L.at(lifts[J.front()].pos-1);
      System u;u.parity(O.at(id),E);u.known(r.p);
      auto&t=tables.try_emplace(e,E).first->second;
      Check S(mx,u,t);
      for(int j:J){
         auto&a=lifts[j];auto&v=L.at(a.pos-1);
         int i=S.test(v,a);stage[i]++;keep[j]=i==3;
      }

   }
   cout<<"Checks "<<C.E.size()<<" "<<groups.size();for(int i:stage)cout<<" "<<i;cout<<endl;
   ofstream o(dst,ios::binary);assert(o);set<int>pos,ids;set<Basis>E;
   for(int j=0;j<int(lifts.size());j++)if(keep[j]){
      auto&a=lifts[j];a.write(o);auto&r=L.at(a.pos-1);
      pos.insert(a.pos);ids.insert(r.id);E.insert(r.E);
   }
   o.close();assert(o);
   cout<<"Second "<<count(keep.begin(),keep.end(),1)<<" "<<pos.size()<<" "<<ids.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIDISJOINT_INCLUDE
int main(int c,char**v){
   assert(c==4);disjoint120::run(v[1],v[2],v[3]);
}
#endif
