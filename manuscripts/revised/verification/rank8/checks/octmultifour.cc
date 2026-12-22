// Precision sixteen at conductor 120. C++17 with assertions enabled.
// Run next to octmultinext.txt and octmultifour.txt.
#define OCTMULTIUNITTRACE_INCLUDE
#include "octmultiunittrace.cc"
#define OCTMULTINEXT_INCLUDE
#include "octmultinext.cc"

namespace basefour {
using next120::line;
using next120::plane;
using next120::D0;
// For the high precision congruences perform the intermediate products
// modulo 2^32.  The output modulus divides 2^32.
F times2(F a,F b,int m){
    assert(m>0&&!(m&(m-1)));
    array<uint32_t,8> h{};
    for(int i=0;i<8;i++)if(a[i])for(int j=0;j<8;j++)if(b[j]){
        uint32_t u=uint32_t(a[i])*uint32_t(b[j]);
        for(int k=0;k<8;k++)h[k]+=u*uint32_t(table[i][j][k]);
    }
    F v{};for(int i=0;i<8;i++)v[i]=h[i]&(m-1);
    return v;
}
int signed_residue(uint32_t u){
    if(u>0x7fffffffU)return -1-int(~u);
    return int(u);
}
constexpr int MOD=2048;
F unit(){
    int c=1;
    while((1+15ll*c*c)%(4*MOD))c+=4;
    return residue(half(basis[3]-3*x-c*prod(2*phi-one,5*x-basis[3])),MOD);
}
array<Basis,2> maps8(){
    array<Basis,2> L{};
    F z=unit();
    assert(power(z,4,MOD)==residue((-1)*one,MOD));
    for(int i=0;i<8;i++){
        F a{},b{};
        for(int l=0;l<4;l++){
            a=a+D0[l][i]*power(z,l,MOD);
            b=b+D0[l+4][i]*power(z,l,MOD);
        }
        b=act(4,b);
        F h[2]={prod(phi,a)+prod(one-phi,b),a+b};
        for(int k=0;k<2;k++)for(int r=0;r<8;r++)
            L[k][r][i]=rem2(pairing(basis[r],h[k]),MOD);
    }
    return L;
}
using Hrow=Row<15>;
Rows<15> equations(int q,int j,const Basis& T){
    int m=16*q;
    static auto L=maps8();
    Rows<15> W;
    for(auto d:D0){
        Hrow c{},b{};
        for(int i=0;i<7;i++){
            c[7+i]=d[i]*(m/8);
            b[i]=(i<6?2:1)*d[i]*(m/16);
        }
        c[14]=d[7]*q*(m/8);
        b[14]=d[7]*q*(m/16);
        W.push_back(c);W.push_back(b);
    }
    for(int i=0;i<8;i+=4)for(int l=0;l<=j;l++){
        F v=l==0?D0[i]+D0[i+1]+D0[i+2]+D0[i+3]:l==1?D0[i+1]+D0[i+3]:D0[i+2]+D0[i+3];
        Hrow c{};
        for(int k=0;k<7;k++)c[k+7]=v[k]*(m/16);
        c[14]=q*v[7]*(m/16)+(l==j?m/2:0);
        W.push_back(c);
    }
    for(F a:T)for(int g=0;g<8;g++){
        F z=residue(act(g,a),m);
        F w=residue(act(5,mul(z,z,m)),m);
        for(auto& J:L){
            F p{},r{};
            for(int i=0;i<8;i++){
                p=p+z[i]*J[i];r=r+w[i]*J[i];
            }
            p=residue(p,m);r=residue(r,m);
            Hrow C{},B{};
            for(int i=0;i<7;i++){
                C[i+7]=2*p[i];
                B[i]=(i<6?2:1)*p[i];B[i+7]=-r[i];
            }
            C[14]=2*q*p[7];
            B[14]=q*(p[7]-r[7]);
            W.push_back(C);W.push_back(B);
        }
    }
    return echelon(W,m);
}
struct Bounds {
    ll base=0;
    ll coeff[7][4]={};
    ll eval(int q,const Hrow& X,int depth)const{
        ll sum=q*base;
        for(int i=0;i<6;i++){
            ll p=coeff[i][0],r=coeff[i][1],u=coeff[i][2],v=coeff[i][3];
            if(i+7<depth){sum+=6*q*min({p,r,u,v});continue;}
            int x=X[i+7],y=X[i],a=abs(x),b=abs(y);
            if(i<depth){u=v=min(u,v);b=y=0;}
            if(p+r<u+v)a=q-b;else b=q-a;
            sum+=3*((a+x)*p+(a-x)*r+(b+y)*u+(b-y)*v);
        }
        ll p=coeff[6][0],r=coeff[6][1],u=coeff[6][2];
        int h=X[13],l=depth>6?2*max(h,-2*h)-q:X[6];
        auto odd=[&](int t){
            return 2*(t+2*h)*p+4*(t-h)*r+6*(depth>6?q-t:t-l)*u;
        };
        sum+=min(odd(max({h,-2*h,l})),odd(depth>6?q:(q+l)/2));
        return sum;
    }
    Bounds(const Cut& c,ll target):base(6*c.base-48*(target+3)){
        for(int k=0;k<7;k++)for(int l=0;l<4;l++)coeff[k][l]=c.ray[k][l];
    }
};
ll upper(ll l,const Cut& c){
    return next120::upper(c,l,next120::energy(l));
}
vector<Basis> orders(int e,int j){
    auto V=global120::classes(16);
    auto X=global120::reduce(V[j],global120::Data(j,16));
    for(int k=5;k<=e;k++)X=global120::lift(X,global120::Data(j,1<<k));
    six120::Search A(e,j);
    for(auto w:X)A.run(w);
    if(e==4)assert(A.O.size()==(j?4276:5037));
    return {A.O.begin(),A.O.end()};
}
}

// Gram forms and vacuum equations through the eighth rotation.
namespace four120 {
using namespace basefour;
using U=uint32_t;
template<int N>using RowU=array<U,N>;
template<int N>struct Tri{
 int m;
 array<RowU<N>,N> A{};
 Tri(int m):m(m){for(int i=0;i<N;i++)A[i][i]=m;}
 bool add(RowU<N> v){
   bool ch=false;
   for(int i=0;i<N;i++){
      int u=v[i]&(m-1);if(!u){v[i]=0;continue;}
      int d=lowbit(u);auto& a=A[i];
      if(U(d)<a[i]){
          U k=invodd(u/d,m);ch=true;
          for(int j=i;j<N;j++)v[j]=(v[j]*k)&(m-1);
          swap(v,a);u=v[i];
      }
      U k=u/a[i];v[i]=0;
      for(int j=i+1;j<N;j++)v[j]-=k*a[j];
   }
   return ch;
 }
 void reduce(){
   for(int i=N-1;i>=0;i--)for(int j=i+1;j<N;j++){
      U k=A[i][j]/A[j][j];
      if(!k)continue;
      for(int l=j;l<N;l++)A[i][l]=(A[i][l]-k*A[j][l])&(m-1);
   }
 }
};
constexpr int n=43;
constexpr int MM=65536*256;
using G=RowU<n>;
// c5,c12,c60,c8,c40,c24,c120,d8,d40,d24,d120, N5 M5 N12 N60, t,a12,b12,..,,Y12..Y5 X12..X5 one
constexpr int C5=0,C12=1,C8=3,D8=7,N5=11,M5=12,N12=13,T=15,A12=16,Y12=28,Y5=34,X12=35,X5=41,One=42;
struct Term {int a,b,i,m;};
struct Mask {
   vector<Term> g[8];
   void add(int h,int a,int b,int i,int m){
      g[h].push_back({a,b,i,m}); if(a!=b)g[h].push_back({b,a,i,m});
   }
   void init(int t){
     if(t==0){
        for(int a=0;a<3;a++)for(int b=a;b<3;b++)add(0,a,b,One,8);
        add(1,0,0,T,4);add(1,0,0,X5,4);
        add(1,0,1,X5,8);add(1,0,2,X5,8);
        add(1,1,1,T,16);add(1,1,1,Y5,-8);
        add(1,1,2,Y5,8);
        add(1,2,2,T,32);add(1,2,2,Y5,-16);add(1,2,2,N5,-8);add(1,3,3,C5,8);
     }else if(t==1){
        add(1,0,0,T,4);add(1,0,0,X5,-4);
        add(1,1,1,T,16);add(1,1,1,Y5,-8);add(1,1,1,N5,-8);
     }else if(t==2||t==3){
        int a=t==2?1:-1;
        add(1,0,0,T,4);add(1,0,0,Y5,-4);
        add(1,1,1,C5,4);add(1,1,1,M5,-4*a);
     }else if(t<8){
        add(1,0,0,T,4);add(1,0,0,Y5,-2);add(1,0,0,N5,-2);
     }else{
        int a=t%2?-1:1;
        add(1,0,0,C5,2);add(1,0,0,M5,2*a);
     }
     for(int h=2;h<8;h++){
        int r=h-2,a=A12+2*r,b=a+1,c=C12+r,d=D8+r-2,x=X12+r,y=Y12+r;
        if(t==0){
           add(h,0,0,a,r<2?2:1);add(h,1,1,b,r<2?8:4);
           if(r<2){
              add(h,0,3,x,4);add(h,1,3,y,-8);
              add(h,2,2,c,8);add(h,3,3,a,8);add(h,3,3,b,8);
           }else{
              add(h,2,2,c,4);add(h,3,3,c,4);
              add(h,2,3,d,4);
           }
        }else if(t==1){
           add(h,0,0,a,r<2?2:1);
           if(r<2){add(h,1,1,a,8);add(h,0,1,x,-4);}
           else add(h,1,1,b,4);
        }else if(t==2||t==3){
           int k=t==2?1:-1;
           add(h,0,0,a,r<2?2:1);
           if(r<2){
              add(h,0,0,x,-2*k);
              add(h,1,1,c,4);add(h,1,1,N12+r,-2*k);
           }else{
              add(h,1,1,a,4);
              add(h,0,1,x,r<4?2:-2*k);
           }
        }else{
           int k=t%2?-1:1;
           int l=((t%4==0||t%4==3)?1:-1)*(r<4?1:-k);
           if(r<2){
              add(h,0,0,t<8?b:c,2);
              add(h,0,0,t<8?y:N12+r,t<8?-2*k:-k);
           }else{
              add(h,0,0,t<8?a:b,t<8?1:2);
              add(h,0,0,t<8?x:y,t<8?l:2*l);
           }
        }
     }
   }
};
struct Input{int a,t,w;};
using Small=RowU<72>;
struct Gram{
 Tri<n> Gs{MM};
 vector<Small> pre;
 int q;
 static constexpr int St=MM;
 Gram(int q,Basis B,Rows<15> R,int phases=12):q(q){
    for(auto v:R){
       G r{};
       for(int i=0;i<15;i++)r[i+Y12]=U(v[i])*16;
       assert(v[14]%q==0);r[One]/=q;
       Gs.add(r);
    }
    for(int i=N5;i<N5+4;i++){
       G r{};r[i]=256*q;Gs.add(r);
    }
    G r{};r[One]=256;Gs.add(r);
    Tri<72> U0(MM);
    array<F,3> b[8];
    for(int i=0;i<8;i++){
       F a=residue(B[i],St),c=times2(a,a,St);
       b[i][0]=radical(a);b[i][1]=radical(act(5,c));b[i][2]=radical(times2(c,c,St));
    }
    for(int i=0;i<8;i++)for(int j=0;j<8;j++)for(int h=0;h<8;h++){
       Small u{};
       for(int l=0;l<8;l++){
          U f=rad[l]*sign(h,eta[l]);
          for(int c=0;c<3;c++)for(int d=0;d<3;d++)
              u[l*9+3*c+d]=U(b[i][c][l])*b[j][d][l]*f;
       }
       U0.add(u);
    }
    U0.reduce();
    for(int t=0;t<72;t++)if(U0.A[t][t]!=MM)pre.push_back(U0.A[t]);
    for(int p=0;p<phases;p++)add(p);
    Gs.reduce();
 }
 void add(int p){
    Mask A;A.init(p);
    static vector<Input> V[]={{{0,0,4}},{{1,0,2},{0,1,-2}},{{2,0,2},{0,2,-1},{1,1,-1}},{{3,0,2},{0,2,-1},{1,1,1}}};
    int k=p==0?4:2;
    for(int a=0;a<k;a++)for(int b=a;b<k;b++){
       if(p>=4&&a==1)continue;
       vector<Term> terms;
       for(int h=0;h<8;h++)for(auto t:A.g[h])
          for(auto X:V[a])if(t.a==X.a)for(auto Y:V[b])if(t.b==Y.a)
             terms.push_back({9*h+3*X.t+Y.t,0,t.i,t.m*X.w*Y.w});
       for(auto& u:pre){
           G r{};for(auto v:terms)r[v.i]+=u[v.a]*v.m;
           Gs.add(r);
       }
    }
 }
 Rows<15> cv(){
    Rows<15> R;
    int step=256*q;
    for(int i=Y12;i<n;i++){
       basefour::Hrow r{};
       for(int j=i;j<n;j++)r[j-Y12]=Gs.A[i][j]%step;
       r[14]=(r[14]*q)%step;R.push_back(r);
    }
    return echelon(R,step);
 }
};
}
namespace four120 {
constexpr int m4=8,m8=17,sizev=m4+m8+43;
constexpr int hn8=17,hm8=21;
using VV=RowU<sizev>;
struct Vac{
 static constexpr int off=25;
 int q;
 Tri<sizev> Z{MM};
 VV K[5][4][8]={};
 void init(){
    for(int i=0;i<7;i++){
       K[0][0][i][off+X12+i]=1;
       K[1][0][i][off+Y12+i]=i==6?1:2;
       if(i<2){
          K[2][0][i][off+N12+i]=1;
          K[2][1][i][off+A12+2*i]=2;K[2][1][i][off+A12+1+2*i]=-2;
          K[3][0][i][i*3]=1;K[3][1][i][i*3+1]=1;K[3][3][i][i*3+2]=1;
          K[3][2][i][off+A12+2*i]=2;K[3][2][i][off+A12+1+2*i]=2;
          K[3][2][i][off+C12+i]=-2;
       }else if(i<6){
          K[2][0][i][hn8+i-2]=1; K[2][1][i][hm8+i-2]=1;
          K[3][0][i][9+(i-2)*2]=1;K[3][2][i][10+(i-2)*2]=1;
          for(int l:{1,3}){
             int t=l==3&&i<4?-2:2;
             K[3][l][i][off+A12+2*i]=t;K[3][l][i][off+A12+1+2*i]=-t;
             K[3][l][i][off+D8+i-2]=l==3?-t:t;
          }
       }else {
          K[2][0][i][off+N5]=1;K[2][1][i][off+M5]=1;
          K[3][0][i][off+T]=4;K[3][0][i][off+Y5]=-2;K[3][0][i][off+N5]=-1;K[3][0][i][off+C5]=-1;
          for(int l=1;l<4;l++)K[3][l][i][5+l]=1;
       }
    }
    for(int t=0;t<=3;t++)K[t][0][7][off+One]=1;
 }
 void add(VV& v,VV y,U t){
    for(int i=0;i<sizev;i++)v[i]+=t*y[i];
 }
 void vac(const Basis& B,int top){
    static auto M=maps8();
    init();
    for(int d=2;d<=top;d++){
      int m=1<<d;
      for(int l=0;l<m/2;l++){
         for(auto& u:K[d][l]){VV v{};add(v,u,q*256);Z.add(v);}
         for(F c:D0){
            VV v{};for(int i=0;i<8;i++)if(c[i])add(v,K[d][l][i],c[i]*16*q);
            Z.add(v);
         }
      }
      for(auto a:B)for(int h=0;h<8;h++){
         F r=act(h,a);F R[5][2]{};
         for(int j=d;j>=0;j--){
            for(int f=0;f<2;f++){
               F y{};for(int i=0;i<8;i++)y=y+r[i]*M[f][i];
               R[j][f]=residue(y,2048);
            }
            r=act(5,times2(r,r,2048));
         }
         for(int f=0;f<2;f++)for(int l=0;l<m/2;l++){
            VV v{};
            for(int j=0;j<=d;j++){
               int m2=1<<max(j-1,0);
               int t=(j<d&&(j==0||!(l&m2)))?-1:1;
               for(int i=0;i<8;i++)add(v,K[j][l%m2][i],R[j][f][i]*t*m2*(32/m));
            }
            Z.add(v);
         }
      }
    }
 }
 Vac(int q,const Basis& B,const Gram& G,int top,int rowScale=65536):q(q){
    for(auto u:G.Gs.A){
       VV v{};copy(u.begin(),u.end(),v.begin()+off);Z.add(v);
    }
    vac(B,top);
    Z.reduce();
    // Each coordinate times rowScale lies in the congruence
    // lattice modulo 2^24.  Thus the search scale is sufficient.
    assert(rowScale>=1&&rowScale<MM&&!(rowScale&(rowScale-1)));
    if(B!=Basis{})for(int i=0;i<sizev;i++){
       VV v{};v[i]=rowScale;
       for(int k=i;k<sizev;k++){
          U d=Z.A[k][k];assert(!(v[k]&(d-1)));
          U u=v[k]/d;
          for(int l=k;l<sizev;l++)v[l]=(v[l]-u*Z.A[k][l])&(MM-1);
       }
       assert(v==VV{});
    }
 }
 Rows<15> cv(){
    Rows<15> R;int step=256*q;
    for(int i=off+Y12;i<sizev;i++){
       basefour::Hrow r{};
       for(int j=i;j<sizev;j++)r[j-(off+Y12)]=Z.A[i][j]%step;
       r[14]=(r[14]*q)%step;R.push_back(r);
    }
    return echelon(R,step);
 }
};
}

// Enumerate the masses and the higher coefficients.
namespace four120 {
constexpr int D=MM/256;
using R14=Row<14>;
struct Cost{
 ll c[13],kv[4];ll base,t;
 Cost(const Cut& x):base(6*x.base),t(x.t){
   for(int i=0;i<6;i++){
      auto [p,r,u,v]=x.ray[i];
      c[2*i+1]=3*(p+r);c[2*i+2]=3*(u+v);
      if(i!=2)assert(p==r&&u==v);else kv[0]=3*(p-r),kv[1]=3*(u-v);
   }
   auto [p,q,u,v]=x.ray[6];
   c[0]=2*p+4*q+6*u;kv[2]=4*(p-q);kv[3]=-6*u;
 }
 ll eval(const R14& X,const int* a)const{
    ll f=base*D+X[9]*kv[0]+X[2]*kv[1]+X[13]*kv[2]+X[6]*kv[3];
    for(int i=0;i<13;i++)f+=a[i]*c[i];
    return f;
 }
};
struct Costs {
 vector<Cost> line,pure;
 Costs(){for(auto& c:next120::line)line.emplace_back(c);for(auto& c:next120::plane)pure.emplace_back(c);}
};
constexpr int off=25;
struct Runner{
 const Costs& costs;
 const Tri<sizev>& H;
 R14 X;
 int a[sizev]={};int* B=a+off+T;
 int lo[13],hi[13],pr[13][32]{};
 ll f[14][32],loss[13][32];
 ll tries[14]{},pass[6]={};
 ll limit=500000000;
 Runner(const Tri<sizev>& Z,const Costs& C):costs(C),H(Z){}
 int den(int j)const{return H.A[j][j];}
 int start(int j)const{
    U w=0;
    for(int i=j+1;i<sizev;i++)w+=H.A[j][i]*a[i]; 
    int d=den(j);
    if(w&(d-1))return MM;
    return ((-w)&(MM-1))/d;
 }
 ll visit[41]{};
 vector<array<int,sizev>> out;
 void save(){
    array<int,sizev> v;copy(a,a+sizev,v.begin());out.push_back(v);pass[5]++;
 }
 int sK(int i){return D-B[2*i+1]-B[2*i+2];}
 bool okrank(){
    int r[2]={};int k=0;
    for(int i=0;i<7;i++){
        if(!(i==6?2*B[0]-X[6]:B[2*i+2]))continue;
        int c=label[i];
        for(int j=0;j<k;j++)c=min(c,c^r[j]);
        if(c){if(k==2)return true;r[k++]=c;}
    }
    return false;
 }
 void hidden(int j){
    if(++visit[j+1]>limit)return;
    if(j<0){save();return;}
    int x=start(j),step=MM/den(j);if(x==MM)return;
    int u=2*B[0]-X[6],l,h;
    int k=j-off;
    if(k>=0){
       if(k==N5){l=2*u-D+abs(a[off+M5]);h=u;}
       else if(k==M5){h=D-u;l=-h;}
       else if(k>=N12){h=2*sK(k-N12);l=-h;}
       else if(k>=D8){h=sK(k-D8+2);l=-h;}
       else if(k>=C8){h=sK(k-C8+2);l=abs(a[off+D8+k-C8]);}
       else if(k>=C12){h=sK(k-C12);l=(abs(a[off+N12+k-C12])+1)/2;}
       else{h=D-2*u+a[off+N5];l=abs(a[off+M5]);}
    }else if(j>=hn8){
       int i=(j-hn8)%4,c=a[off+C8+i],d=a[off+D8+i];
       if(j>=hm8){h=2*c;l=-h;}
       else{
           int t=a[hm8+i];
           l=max(-t-2*(c+d),t-2*(c-d));
           h=min(-t+2*(c+d),t+2*(c-d));
       }
    }else if(j>=9){
       int i=(j-9)/2;h=2*(sK(i+2)-a[off+C8+i]);l=-h;
    }else{
       int i=j/3;
       h=i==2?D-2*u+a[off+N5]-a[off+C5]:2*(sK(i)-a[off+C12+i]);
       for(int k=j+1;k<3*i+3;k++)h-=abs(a[k]);
       l=-h;
    }
    for(int v=l+rem2(x-l,step);v<=h;v+=step){a[j]=v;hidden(j-1);if(visit[j]>limit)return;}
 }
 void rec(int j){
    if(++tries[j+1]>limit)return;
    if(j<0){
       pass[1]++;
       ll z=0;
       for(int l=0;l<(int)costs.line.size();l++){
          if(!costs.line[l].t)continue;
          z=max(z,divide_down(costs.line[l].eval(X,B),48*D)-1);
       }
       ll b=z/10000-1;
       if(b<950){pass[2]++;if(okrank())hidden(off+T-1);return;}
       ll u=next120::energy(b);
       for(auto& c:costs.pure){
          ll v=c.eval(X,B);
          if(v>48*D*(max(u+c.t*b/10000,S+(c.t+6)/7)+3))return;
       }
       pass[3]++;if(okrank()){pass[4]++;hidden(off+T-1);}
       return;
    }
    int i=j+off+T,l=lo[j],h=j%2?D-B[j+1]:hi[j],step=MM/den(i);
    int v=start(i);if(v==MM)return;
    for(v=l+rem2(v-l,step);v<=h;v+=step){
       B[j]=v;
       bool ok=true;
       for(int k=0;k<(int)costs.line.size();k++){
          int delta=v-(j%2?h:pr[j][k]);
          if((f[j][k]=f[j+1][k]+loss[j][k]*delta)>0){ok=false;break;}
       }
       if(ok)rec(j-1);
       if(tries[j]>limit)return;
    }
 }
 void run(const Hrow& y,int q){
   for(int i=0;i<14;i++)X[i]=a[off+Y12+i]=y[i]*(D/q);
   a[off+One]=D;
   lo[0]=max({X[13],-2*X[13],X[6]});hi[0]=(D+X[6])/2;
   for(int i=0;i<6;i++){
      lo[1+2*i]=abs(X[7+i]);lo[2+2*i]=abs(X[i]);
      hi[1+2*i]=D-lo[2+2*i];hi[2+2*i]=D-lo[1+2*i];
   }
   for(int k=0;k<(int)costs.line.size();k++){
      auto& c=costs.line[k];
      for(int j=0;j<13;j++){
          ll p=(j==0||j%2)?c.c[j]:c.c[j]-c.c[j-1];
          loss[j][k]=p;pr[j][k]=(p<0?hi:lo)[j];
          B[j]=j%2?hi[j]:pr[j][k];
          if(j>0&&j%2==0)B[j-1]=D-B[j];
      }
      f[13][k]=c.eval(X,B)-48*D*(c.t/7+3);
      if(f[13][k]>0)return;
   }
   pass[0]++;
   rec(12);
 }
};
}

// Stable Fourier subspaces on induction.
namespace four120 {

using Spec=array<int,sizev>;
constexpr int M0=1<<17;
struct Z{
 U a,b,c,d;
 Z operator+(Z y)const{return {a+y.a,b+y.b,c+y.c,d+y.d};}
 Z operator-(Z y)const{return {a-y.a,b-y.b,c-y.c,d-y.d};}
 Z operator*(U m)const{return {m*a,m*b,m*c,m*d};}
 Z operator*(Z y)const{return {
   a*y.a-b*y.d-c*y.c-d*y.b,
   a*y.b+b*y.a-c*y.d-d*y.c,
   a*y.c+b*y.b+c*y.a-d*y.d,
   a*y.d+b*y.c+c*y.b+d*y.a};}
 Z bar()const{return {a,-d,-c,-b};}
 Z shift(int g)const{auto z=g&1?bar():*this;return g&2?Z{z.a,-z.b,z.c,-z.d}:z;}
 U any()const{return a|b|c|d;}
 bool div(U m)const{return !(any()&(m-1));}
 Z divide(int k)const{assert(div(1<<k));return {a>>k,b>>k,c>>k,d>>k};}
 Z strip(int j)const{if(!j)return *this;return (*this*Z{1,0,U(-1),0}).divide(1);}
 Z inv()const{
   Z p{1};for(int i=0;i<32;i++)p=p*(Z{2}-p*(*this));assert((p*(*this)-Z{1}).any()==0);return p;
 }
 bool pos()const{return (a+b+c+d)%2==0;}
};
constexpr Z root[4]={{1},{0,1},{0,0,1},{0,0,0,1}};
using Mat=array<Z,8>;
// Independent integral vectors in the spans of stable modes.
struct Order {
 vector<F> W[256]; 
 Order(){
    for(int r=0;r<6561;r++){
       int u=r,m=0;F w{};
       for(int i=0;i<8;i++){w[i]=u%3-1;u/=3;}
       if(u==0&&r>=3280)continue;
       for(int i=0;i<8;i++){
          int f=0;for(int j=0;j<8;j++)f+=sign(i,j)*w[j];
          if(f)m|=1<<i;
       }
       for(int h=1;h<256;h+=2)if((h&m)==m)W[h].push_back(w);
    }
    for(int h=1;h<256;h+=2){
       vector<F> best;
       int p[8]={};
       for(auto w:W[h]){
          int x=0;for(int i=0;i<8;i++)x|=(w[i]&1)<<i;
          for(int i=0;i<8;i++)if(x>>i&1){
             if(!p[i]){p[i]=x;best.push_back(w);break;}
             x^=p[i];
          }
       }
       W[h]=best;
    }
 }
};
const Order& on(){static Order t;return t;}
struct Phase {
 Mat p{},r{};
 int st=0;
 map<int,vector<Mat>> test;
 void init(Mat z){
    p=z;
    for(int i=0;i<8;i++){
       for(int h=0;h<8;h++)r[i]=r[i]+p[h]*sign(h,i);

    }
 }
 void finish(){
    st=0;
    U m=4*D;
    for(int i=0;i<8;i++){
       Z u=r[i];
       for(auto z:root)if((u-z*m).div(1<<22)||(u+z*m).div(1<<22))st|=1<<i;
    }
    assert(st&1);
 }
 vector<Mat>& get(int mask){
    assert((mask&1)&&(mask&st)==mask);
    auto it=test.find(mask);if(it!=test.end())return it->second;
    auto& v=test[mask];
    for(auto& w:on().W[mask]){
       Mat f{};
       for(int i=0;i<8;i++)if(mask>>i&1){
          int s=0;for(int k=0;k<8;k++)s+=w[k]*sign(k,i);
          Z t=r[i].bar().divide(18)*s;
          for(int k=0;k<8;k++)f[k]=f[k]+t*sign(k,i);
       }
       for(int k=0;k<8;k++)f[k]=f[k]*p[k];
       v.push_back(f);
    }
    return v;
 }
};

struct Stable {
 const Spec& a;
 int j;
 Mat C{},q0{};
 Phase P[5];
 bool top=false,known=true;
 Z cond[8]{};
 using Poly=array<array<int,8>,4>;
 Mat encode(Poly K){
    Mat v{};
    for(int l=0;l<4;l++)for(int h=0;h<2;h++){
       Z u{};
       for(int i=0;i<4;i++){
           int x=inner_product(D0[i+4*h].begin(),D0[i+4*h].end(),K[l].begin(),0);
           assert(x%8==0);
           u=u+root[i]*(x/8);
       }
       for(int k=0;k<4;k++)v[k+4*h]=v[k+4*h]+u.shift(k)*root[l];
    }
    return v;
 }
 Stable(const Spec& a,int j,const Vac& V):a(a),j(j){
   for(int t=0;t<=3;t++){
      Poly k{};
      for(int l=0;l<4;l++)for(int i=0;i<8;i++){
         U f=0;for(int h=0;h<sizev;h++)f+=V.K[t][l][i][h]*a[h];
         k[l][i]=signed_residue(f);
      }
      if(t==2){k[2]=k[1];k[1]={};}Mat z=encode(k);P[t].init(z);P[t].finish();
   }
   C=P[0].p;
   int e=0;Mat z{};U proof=0;
   int num=0,active=-1;
   for(int i=0;i<7;i++){
      int t;
      if(i<6)t=D-a[off+A12+i*2]-a[off+A12+i*2+1]-(i<2?a[off+C12+i]:0);
      else t=D-4*a[off+T]+2*a[off+Y5]+a[off+N5]-a[off+C5];
      if(!t)continue;
      int k=i<2||i==6?0:a[off+C12+i];
      proof|=t-k;
      num++;active=i;
      for(int l=0;l<8;l++)z[l]=z[l]-Z{U(t*sign(label[i],l))};
   }
   known=!proof;
   if(!num){P[4].init(Mat{Z{},Z{4*D}});P[4].finish();top=true;}
   if(num&&(!proof||num==1)){
      if(proof){
         int u=0;for(auto p:z)if(p.a){u=abs(signed_residue(p.a));break;}
         if(u>=D)return;
         int m=1;while((m<<1)<=u)m<<=1;
         for(int i=0;i<8;i++)z[i]=Z{U(-m*sign(label[active],i))};
      }
      z[0]=z[0]+Z{4*D};for(int k=0;k<8;k+=2)swap(z[k],z[k+1]); P[4].init(z);P[4].finish();top=true;
   }
 }
 int apply(const Mat& f,bool parity=false){
    for(int g=0;g<8;g++){
      Mat x{};for(int k=0;k<8;k++)x[k]=f[k^g];
      for(int t=top?4:3;t>=1;t--){
          for(auto& u:P[t].get(P[t].st)){
             Z z{};for(int k=0;k<8;k++)z=z+u[k]*x[k];
             if(!z.div(32*D))return t;
          }
          if(!parity||(t==4&&!known))continue;
          int st=P[t].st&P[t-1].st;
          auto& U1=P[t].get(st);auto& U2=P[t-1].get(st);
          for(int i=0;i<int(U1.size());i++){
             Z z{};for(int k=0;k<8;k++)z=z+U1[i][k]*x[k];
             Z b{};for(int k=0;k<8;k++)b=b+U2[i][k]*x[k]*x[k];
             if(!z.div(32*D)||!b.div(32*D))return 4+t;
             Z w=z.divide(21);
             if(!(w*w-b.divide(21)).div(2))return 4+t;
          }
      }
    }
    return 0;
 }
 int run(int e,bool parity=false){
    Mat c{};
    for(int i=0;i<8;i++){c[i]=C[i].divide(16-e).strip(j);q0[i]=c[i].inv();}
    Mat f{};
    for(int l=1;l<8;l++){
       for(int i=0;i<8;i++)f[i]=c[i^l]*q0[i];
       int k=apply(f,parity);if(k)return k;
    }
    return 0;
 }
};
}
namespace four120 {
using next120::trace_form;
using next120::dot;
using next120::radical_form;
using next120::odd_form;
using next120::signum;
using global120::rho;
const int m0=65536,mz=16;
using Eql=Tri<33>;
// The global trace, dyadic unit and odd Weyl equations.
struct Odd{
 int q,j;Eql H{m0};
 set<F> Z;
 Odd(int e,int j,const Basis& B):q(1<<e),j(j){
    Basis W=six120::orbit_order(B);
    for(auto& a:W)a=(64/q)*a;
    auto T=six120::kernel(W,255);
    auto V=six120::strip(T,j);
    six120::Slice S(V,j,false);
    S.each([&](F z){
       if(six120::C.good(z,j,true))for(int k=1;k<mz;k+=2)Z.insert(residue(k*z,mz));
       return false;
    });
    for(auto a:B)for(int g=0;g<8;g++){
       F y=residue(act(g,a),2*q);
       eq(H,{},trace_form(y),(-1)*trace_form(times2(y,y,2*q)),0,m0/(2*q));
    }
    eq(H,odd_form(0),{},{},-1);
    eq(H,{},trace_form(one),{},-q);
    eq(H,{},{},trace_form(one),-q);
    for(int i=0;i<8;i++){
       RowU<33> v{};v[16+i]=m0/mz;v[24+i]=-m0/mz;H.add(v);
    }
 }
 void eq(Eql& H,F o,F y,F b,int c=0,int k=1){
   RowU<33> v{};
   for(int i=0;i<8;i++){
       v[i]=k*o[i];v[8+i]=k*y[i];
       v[16+i]=k*dot(prod(basis[i],j?prod(rho,rho):one),b);
   }
   v[32]=k*c;H.add(v);
 }
 bool affine(Eql& A,F z)const{
    for(int i=24;i<=32;i++){
       U r=A.A[i][32];for(int h=i;h<32;h++)r+=z[h-24]*A.A[i][h];
       if(r&(m0-1))return false;
    }
    return true;
 }
 void add(Eql& A,const Spec& a){
    int k=off;
    F f=radical_form(1);
    if(a[k+Y5]==D){
       eq(A,2*q*odd_form(1),f,{});
       if(2*a[k+X5]==-D)eq(A,{},(-1)*f,2*f);
    }
    int u[]={-2,-2,4,4,-4,-4};
    for(int i=0;i<6;i++){
       int p=a[k+A12+2*i],b=a[k+A12+2*i+1],x=a[k+X12+i],y=a[k+Y12+i];
       F f=radical_form(2+i);
       if(!p)eq(A,{},{},f);
       if(!b)eq(A,{},f,{});
       if(p+b==D&&abs(x)==p&&abs(y)==b){
           eq(A,2*q*odd_form(2+i),(-u[i]/2*sign(5,label[i])*signum(y))*f,(-u[i]*signum(x))*f);
       }
    }
 }
 bool ok(Eql& U)const{
    if(U.A[32][32]!=m0)return false;
    for(auto z:Z)if(affine(U,z))return true;
    return false;
 }
 bool pass(const Spec& a){
    Eql A=H;add(A,a);return ok(A);
 }
};
}
namespace four120 {
// The stable tests over the local character algebra.
struct Space{
 int e,j,q,m;
 Stable& S;
 Tri<32> T;
 vector<RowU<32>> R;
 Mat L[8];
 using Vec=RowU<32>;
 static Z at(const Vec& r,int h){return {r[h*4],r[h*4+1],r[h*4+2],r[h*4+3]};}
 static void put(Vec& r,int h,Z z){r[h*4]=z.a;r[h*4+1]=z.b;r[h*4+2]=z.c;r[h*4+3]=z.d;}
 void reduce(){
    T.reduce();R.clear();for(int i=0;i<32;i++)if(T.A[i][i]!=U(m))R.push_back(T.A[i]);
 }
 Space(int e,Stable& S):e(e),j(S.j),q(1<<e),m(32*q),S(S),T(m){
    constexpr int n=8;
    for(int t=1;t<(S.top?5:4);t++)for(auto& v:S.P[t].get(S.P[t].st)){
       Vec z{};
       for(int s=0;s<8;s++){
          for(int h=0;h<8;h++)put(z,h^s,v[h].divide(16-e));
          T.add(z);
       }
    }
    for(int i=0;i<n;i++){
       S.q0[i]=S.C[i].divide(16-e).strip(j).inv();
       for(int k=0;k<n;k++)L[k][i]=S.C[i^k].divide(16-e).strip(j)*S.q0[i];
    }
    reduce();
 }
 bool test(const Mat& f)const{
    for(auto& r:R){
       Z z{};for(int i=0;i<8;i++)z=z+at(r,i)*f[i];
       if(!z.div(m))return false;
    }
    return true;
 }
 bool add(const Mat& f){
    bool ch=false;
    for(auto& r:R){
       Vec w{};
       for(int i=0;i<8;i++)put(w,i,at(r,i)*f[i]);
       if(T.add(w))ch=true;
    }
    if(ch)reduce();
    return ch;
 }
 bool lambda(){
    while(1){
       bool ch=false;
       for(int k=1;k<8;k++)ch|=add(L[k]);
       if(!test(L[0]))return false;
       if(!ch)return true;
    }
 }
 bool gamma(){
    bool ch=false;
    for(int t=1;t<4;t++){
       Mat B[8];
       for(int k=0;k<8;k++)for(int i=0;i<8;i++)
          B[k][i]=S.P[t].p[k^i].divide(16-e).strip(j)*S.q0[i];
       for(int k=0;k<8;k++)for(int l=0;l<8;l++){
          Mat f{};for(int i=0;i<8;i++)f[i]=B[k][i]*B[l][i].bar();
          ch|=add(f);if(ch&&!test(L[0]))return false;
       }
    }
    return !ch||lambda();
 }
 static F unit4(){
   int c=1;while(rem2(1+15ll*c*c,1<<17))c+=4;
   return residue(half(basis[3]-3*x-c*prod(2*phi-one,5*x-basis[3])),1<<16);
 }
 static F cv(Z v){
   static F z=unit4(),i=times2(z,z,1<<15),r=times2(i,z,1<<15);
   return residue((v.a&4095)*one+(v.b&4095)*z+(v.c&4095)*i+(v.d&4095)*r,4096);
 }
 void beta(Eql& A){
    F fac[8];F r=j?prod(rho,rho):one;
    for(int h=0;h<8;h++){
       auto y=act(h,r);if(j)y=half(prod(y,one-cv(root[2])));
       fac[h]=residue(y,4096);
    }
    for(auto& v:R){
       RowU<33> row[8]{};
       for(int h=0;h<8;h++){
           auto b=times2(cv(at(v,h)*S.q0[h]),fac[h],m);
           for(int i=0;i<8;i++){
              auto c=times2(b,act(h,basis[i]),m);
              for(int l=0;l<8;l++)row[l][16+i]+=(m0/m)*c[l];
           }
       }
       for(auto& w:row)A.add(w);
    }
 }
};
}

namespace four120 {
// Independent energies for mixed signs, followed by the first pure tests.
struct Screen{
    int q;
    using Table=array<vector<Bounds>,21>;
    vector<Bounds> tests,pure;
    Table sparse,dense;
    map<R14,bool> cache;
    int extra=0;
    Screen(int q):q(q){
        for(auto& c:line)tests.emplace_back(c,c.t/7);
        for(auto& c:plane)pure.emplace_back(c,upper(950,c));
        for(int i=0;i<7;i++)for(int j=0;j<3;j++){
            int k=3*i+j;
            for(auto& c:next120::mixed[k])sparse[k].emplace_back(c,-3);
            Coeff A{},B{};
            if(!j)A[i]=S;else B[i]=(j==1?S:-S);
            for(int x=0;x<=9;x++)for(int y=0;y<=9;y++)for(int h=0;h<=9;h++)
               dense[k].emplace_back(Cut(x*S/2,y*S/2,0,h*S/2,A,B),-3);
        }
    }
    ll mixed(const Hrow& X,const Table& support)const{
        ll sum=0;
        for(int i=0;i<7;i++){
           ll w[3]={-3*S,-3*S,-3*S};
           for(int j=0;j<3;j++)for(auto& c:support[3*i+j])
               w[j]=max(w[j],divide_down(c.eval(q,X,0),48*q)-1);
           w[0]=max(w[0],S/196);
           if(w[1]+w[2]>0)return -1;
           ll a=-min(w[1],w[2]);
           sum+=(a*a+w[0]-1)/w[0];
        }
        return sum;
    }
    bool possible(const Hrow& X,int depth)const{
        for(auto& c:tests)if(c.eval(q,X,depth)>0)return false;
        return true;
    }
    bool pass(const Hrow& X){
        ll z=0;
        for(int i=0;i<int(tests.size());i++){
            ll r=tests[i].eval(q,X,0);
            if(r>0)return false;
            if(line[i].t)z=max(z,divide_down(r,48*q)+line[i].t/7);
        }
        R14 key{};
        for(int i=0;i<14;i++)key[i]=(i==2||i==6||i==9||i==13)?X[i]:abs(X[i]);
        auto [it,fresh]=cache.emplace(key,false);
        if(!fresh)return it->second;
        ll l=z/10000-1;
        ll u=mixed(X,sparse);
        if(u<0)return false;
        assert(l>=950);
        if(u>=39*S/10){
            ++extra;
            assert(l>=1250);
            u=mixed(X,dense);
            if(u<0)return false;
            assert(u<401*S/100);
        }
        ll B=next120::energy(l);
        for(int i=0;i<int(pure.size());i++){
            ll v=pure[i].eval(q,X,0);
            if(v>0)return false;
            if(v>48*q*(next120::upper(plane[i],l,B)-upper(950,plane[i])))return false;
        }
        return it->second=true;
    }
};

struct Scan{
    int q;
    Screen& energy;
    Runner& run;
    Rows<15> H;
    Hrow X{};
    Scan(int q,Screen& E,Runner& R,Vac& V):q(q),energy(E),run(R),H(V.cv()){
        X[14]=1;
        if(H[14][14]==256*q)rec(13);
    }
    void rec(int i){
        if(i<0){if(energy.pass(X))run.run(X,q);return;}
        if(i<13&&((i+1)%3==0||i==6)&&!energy.possible(X,i+1))return;
        auto& t=H[i];int d=t[i];
        int a=inner_product(t.begin()+i+1,t.end(),X.begin()+i+1,0);
        if(a%d)return;
        int step=256*q/d;
        int lo=i==13?(-q/2):i==6?max(2*X[13],-4*X[13])-q:i>6?-q:-q+abs(X[i+7]);
        int hi=i==13?q-1:i>=6?q:q-abs(X[i+7]);
        for(int v=lo+rem2(-a/d-lo,step);v<=hi;v+=step){
            X[i]=v;
            rec(i-1);
        }
    }
};

struct Coarse{
    int e,j,q;
    vector<Basis> O;
    Screen screen;
    Costs costs;
    ll count[16]{};
    Coarse(int e,int j):e(e),j(j),q(1<<e),O(basefour::orders(e,j)),screen(q){}
    vector<Spec> search(const Basis& B){
        Gram G(q,B,basefour::equations(q,j,B));
        Vac V(q,B,G,3);
        Runner R(V.Z,costs);
        Scan scan(q,screen,R,V);
        for(auto u:R.tries)assert(u<R.limit);
        for(auto u:R.visit)assert(u<R.limit);
        count[0]+=R.out.size();
        vector<Spec> out;
        if(R.out.empty())return out;
        Odd L(e,j,B);
        if(L.Z.empty())return out;
        for(auto& a:R.out){
            count[1]++;
            Eql A=L.H;L.add(A,a);
            if(!L.ok(A))continue;
            count[2]++;
            Stable H(a,j,V);
            if(H.run(e,true))continue;
            count[3]++;
            Space S(e,H);
            assert(S.test(S.L[0]));
            if(!S.lambda()||!S.gamma())continue;
            count[4]++;
            S.beta(A);if(!L.ok(A))continue;
            count[5]++;
            out.push_back(a);
        }
        return out;
    }
    void report(){
        cout<<"Orders "<<O.size()<<" groups "<<screen.cache.size()<<" extra "<<screen.extra<<endl;
        cout<<"Gram and arithmetic";
        for(int k=0;k<=5;k++)cout<<" "<<count[k];
        cout<<endl;
    }
};
}

namespace four120 {
using Profile=array<int,17>;
Profile profile(const Spec& a){
    Profile p{};
    for(int i=0;i<17;i++){
        int v=a[i<13?off+T+i:i==13?off+Y12+2:i==14?off+Y5:i==15?off+X12+2:off+X5];
        assert(v%(D/256)==0);
        p[i]=v/(D/256);
    }
    return p;
}
struct Planes {
    using Tag=pair<int,Profile>;
    set<Tag> done;
    // At tag 5 the mode of conductor five is fixed at three.
    // At tag 24 its normalized second coefficient is at least -.927.
    ll bound(Tag key,ll x,ll y,ll t,Coeff A={},Coeff B={})const{
        auto& p=key.second;
        Cut c(x,y,t,0,A,B);
        if(key.first!=0){
            bool five=key.first==5;
            int k=five?6:4;
            ll u=x,v=y;
            for(int i=0;i<7;i++){
               u+=A[i]*sign(i+1,label[k]);
               v+=B[i]*sign(i+1,label[k]);
            }
            ll rt=isqrt(ll(conductor[k])*1000000000000LL);
            auto norm=[&](ll z){assert(z<=0);return divide_down(1000000*z,rt);};
            auto& r=c.ray[k];
            if(five){
               r[0]=norm(-abs(u-v-t));
               r[1]=norm(divide_down(-abs(-u-2*v+t),2));
               r[2]=r[3]=norm(-abs(v));
            }else{
               assert(key.first==24&&p[10]==128);
               r[2]=r[3]=norm(min(2*v,divide_down(-927*v,500)));
            }
        }
        ll f=6*256*c.base;
        for(int i=0;i<6;i++){
            auto [b,d,u,v]=c.ray[i];
            int X=i==2?p[15]:0,Y=i==2?p[13]:0;
            assert(i==2||(b==d&&u==v));
            int a=p[1+2*i],g=p[2+2*i];
            f+=3*((a+X)*b+(a-X)*d+(g+Y)*u+(g-Y)*v);
        }
        auto r=c.ray[6];
        f+=2*(p[0]+2*p[16])*r[0]+4*(p[0]-p[16])*r[1]+6*(p[0]-p[14])*r[2];
        return divide_down(f,48*256)-1;
    }
    void load(const char* name){
        ifstream f(name);assert(f);
        int flag;int count=0;
        while(f>>flag){
            Tag key;key.first=flag;
            for(int& v:key.second){assert(f>>v);assert(abs(v)<=256);}
            ll x,y,t;int n;
            assert(f>>x>>y>>n);
            assert(abs(x)<=4000000&&abs(y)<=4000000);
            ll lower=bound(key,1000*x,1000*y,S);
            if(!n)assert(7*lower>S+7);
            else{
                assert(n==1);
                ll l=lower/1000-1;
                assert(l>=9400&&l*7<100000);
                int end;
                assert(f>>end>>x>>y>>t);
                assert(end==14286&&max({abs(x),abs(y),abs(t)})<=4000000);
                Coeff A{},B{};
                for(int i=0;i<7;i++){
                    ll r;assert(f>>r);assert(abs(r)<=300000);
                    A[i]=-((r*r+99)/100); B[i]=2000*r;
                }
                ll b=7*S-30000*l-12*isqrt(l*(100000-6*l)*1000000LL);
                ll u=max(b+(1000*t*l+99999)/100000,S+(1000*t+6)/7);
                assert(bound(key,1000*x,1000*y,1000*t,A,B)>u+3);
            }
            done.insert(key);
            count++;
        }
        assert(f.eof()&&count>0);
    }
    bool excludes(const Spec& a,int tag=0)const{return done.count({tag,profile(a)});}
};
}

// Rows on the non-induction portion of the twist-one subspace.
namespace four120 {
struct PS{
 const Spec& a;int q,e,j;
 Space& S;
 static constexpr int M=1<<18,N=21;
 using R=RowU<N>;
 using Col=array<int,N>;
 Tri<N> G{M};
 Col max2{},X{};
 int vc=0,st1,st2;
 int trials[5]={},limit=500000;
 int per[7]={},aa[7],bb[7],xx[7],yy[7],dd[7];
 int passes=0;
 vector<Col> out;
 static int size(int mask){
    if(mask==0)return 1;
    int r=0;
    for(int h=0;h<8;h++){
       int a=0;
       for(int i=0;i<7;i++)if(mask>>i&1)a|=sign(label[i],h)==1?1:2;
       if(a!=3)r++;
    }
    return 8/r;
 }
 static int idx(int t,int l){return (2-t)*7+l;}
 int C(int i){return X[idx(0,i)];}
 int B(int i){return X[idx(1,i)];}
 int J(int i){return X[idx(2,i)];}
 
 void add(R& v,int t,int l,U x){v[idx(t,l)]+=U(x);}
 void zero(int t,int l){R v{};v[idx(t,l)]=1;G.add(v);}
 void initmass(){
   bool on=true;
   for(int i=0;i<6;i++){
      int A=a[off+A12+2*i],B=a[off+A12+2*i+1],X=a[off+X12+i],Y=a[off+Y12+i];
      if(A+B!=D)on=false;
      aa[i]=A/(D/q);bb[i]=B/(D/q);xx[i]=X/(D/q);yy[i]=Y/(D/q);
      int d=dd[i]=i<2||i>=4?-1:1;
      int x=xx[i],y=yy[i],a=aa[i],b=bb[i];
      max2[idx(0,i)]=8*(q*a-x*x);
      max2[idx(1,i)]=32*(q*b-y*y);
      max2[idx(2,i)]=128*a*b;
      if(a&&abs(x)==a){R r{};add(r,2,i,1);add(r,0,i,-4*signum(x));G.add(r);}
      if(b&&abs(y)==b){R r{};add(r,2,i,1);add(r,1,i,2*signum(y));G.add(r);}
   }
   int t=a[off+T]/(D/q),r=a[off+X5]/(D/q),v=a[off+Y5]/(D/q);
   if(2*t-v!=q)on=false;
   max2[idx(0,6)]=4*q*(t+r)-8*r*r;
   max2[idx(1,6)]=8*(q*q-v*v);
   for(int i=0;i<N;i++)if(!max2[i]){R r{};r[i]=1;G.add(r);}
   assert(on);
 }
 PS(const Spec& a,int e,int j,Space& S,const Basis& W):a(a),q(1<<e),e(e),j(j),S(S){
    initmass();
    st1=sval(S.S.P[1].p[0].divide(16-e))>j;
    st2=sval(S.S.P[2].p[0].divide(16-e))>j;
    static auto Y=maps8();
    for(int t=0;t<5;t++)for(auto d:D0){
       R v{};for(int l=0;l<7;l++)if(t<2||(t==2&&l<2)||(t>=3&&l>=2&&l<6))add(v,min(t,2),l,d[l]*(M/8)*(t==4?-dd[l]:1));G.add(v);
    }
    for(auto& r:S.R){
       R t[4]{};
       for(int k=0;k<7;k++){
          Z h{};for(int l=0;l<8;l++){
             Z z{};
             for(int i=0;i<4;i++)z=z+root[i]*D0[(l&4)+i][k];
             z=z.shift(l);
             if(j)z=z*(root[0]-root[2]); else z=z*2;
             h=h+z*S.S.q0[l]*S.at(r,l);
          }
          int g=M/(512*q);
          add(t[0],0,k,h.a*g);add(t[1],0,k,h.b*g);add(t[2],0,k,h.c*g);add(t[3],0,k,h.d*g);
       }
       for(auto v:t)G.add(v);
    }
    for(auto z:W)for(int h=0;h<8;h++){
       F b=act(h,z);
       F A[8][2]{};int n=4;
       for(int l=0;l<=n;l++){
          for(int k=0;k<2;k++){
             F v{};for(int i=0;i<8;i++)v=v+b[i]*Y[k][i];
             A[l][k]=residue(v,2048);
          }
          b=act(5,times2(b,b,2048));
       }
       for(int t=0;t<=n;t++)for(int k=0;k<2;k++){
          int f=M/(8*q*(1<<t));
          auto put=[&](R& r,int u,int w,int d){
             for(int i=0;i<7;i++)add(r,u,i,d*f*A[w][k][i]);
          };
          for(int l=0;l<(1<<max(0,t-1));l++){
             R r{};put(r,0,t,t?-1:1);
             if(t)put(r,1,t-1,t==1||l%2?1:-1);
             if(t>=2)for(int i=0;i<6;i++){
                int y=0;
                if(l%2&&i<2)y=2*f*A[t-2][k][i]*(t==2||(l&2)?1:-1);
                if(t>=3&&l%2&&i>=2)y=4*f*A[t-3][k][i]*(t==3||(l&4)?1:-1)*(l&2?-dd[i]:1);
                add(r,2,i,y);
             }
             G.add(r);
          }
       }
    }
    G.reduce();
 }
 static int sval(Z h){
    if(h.div(1<<23))return 100;
    int k=0;while(h.div(2)){h=h.divide(1);k+=4;}
    while(h.pos()){
       h=(h*Z{1,1,1,1}).divide(1);k++;
    }
    return k;
 }
 Mat eval(int t){
    Mat v{};for(int g=0;g<8;g++){
      Z z{};
      for(int l=0;l<4;l++){
         int u=0;for(int i=0;i<7;i++)u+=X[idx(t,i)]*D0[l+(g&4)][i];
         assert(!(u%8));z=z+root[l]*U(u/8);
      }
      v[g]=z.shift(g);
    }
    return v;
 }
 Mat ct{},bt{},jt{},lt{};
 bool check(int t){
    trials[t]++;
    if(t==0){
       ct=eval(t);vc=sval(ct[0]);if(vc<j||vc>=4*(e+2)||vc!=sval(ct[4]))return false;
       Mat y{};for(int i=0;i<8;i++)y[i]=ct[i].strip(j)*S.S.q0[i];
       if(!S.test(y)||S.S.apply(y,true))return false;
    }else if(t==1){
       bt=eval(t);if(sval(bt[0])<vc+st1||sval(bt[4])<vc+st1)return false;
    }else if(t==2){
       auto u=X;
       for(int i=2;i<6;i++)X[idx(2,i)]=0;
       jt=eval(2);
       X=u;
       Mat qt{};
       for(int h=0;h<8;h++){
          int n=0;for(int i=2;i<6;i++)n+=J(i)*dd[i]*sign(label[i],h);
          assert(!(n%4));qt[h]=Z{U(n/4)};
          if(sval(jt[h])<vc+st2)return false;
          if(sval(qt[h])<vc+(sval(S.S.P[3].p[0].divide(16-e))>j))return false;
       }
       lt=qt;
    }
    return true;
 }
 bool good(int mask,int t){
    if(t<2)return true;int s=size(mask);
    for(int l=0;l<6;l++){
       int a=aa[l],b=bb[l],x=xx[l],y=yy[l],u=J(l),c=C(l),z=B(l);
       ll n=0,d=1;
       auto add=[&](ll w,ll t){
           assert(t>0);
           ll k=gcd(d,t);
           n=n*(t/k)+w*(d/k); d*=t/k;
       };
       if(a*b)add(u*u,128*a*b);
       if(abs(x)<a){ll r=4*c*a-x*u;add(r*r,128*q*a*(a*a-x*x));}
       if(abs(y)<b){ll r=2*z*b+y*u;add(r*r,128*q*b*(b*b-y*y));}
       if(n*s>d)return false;
    }
    return true;
 }
 bool keep5=false;
 void rec(int k,int mask){
    assert(++trials[4]<limit);
    if((k+1)%7==0&&k<N-1){
       int t=2-(k+1)/7;
       if(!check(t)||!good(mask,t))return;
    }
    if(k<0){out.push_back(X);return;}
    auto& r=G.A[k];U x=0;
    for(int h=k+1;h<N;h++)x-=r[h]*X[h];
    if(x&(r[k]-1))return;
    int step=M/r[k],u=(x&(M-1))/r[k];
    if(!u&&(!keep5||k<N-1)){X[k]=0;rec(k-1,mask);}
    int bit=k%7,m=mask|(1<<bit),s=size(m);
    for(int h=k+1;h<N;h++)if(s*X[h]*X[h]>max2[h])return;
    int hi=isqrt(max2[k]/s),lo=!mask||s>size(mask)?1:-hi;
    for(int v=lo+rem2(u-lo,step);v<=hi&&trials[4]<limit;v+=step)if(v){X[k]=v;rec(k-1,m);}
 }
};
}

// Signed orbit sums for the odd Weyl row.
namespace four120 {
template<int N>vector<RowU<N>> ker(Tri<N>& T){
  int m=T.m;T.reduce();
  vector<RowU<N>> A;
  for(int i=0;i<N;i++){
    if(T.A[i][i]==1)continue;
    RowU<N> v{};v[i]=m/T.A[i][i];
    for(int k=i-1;k>=0;k--){
       U z=0;for(int l=k+1;l<N;l++)z-=T.A[k][l]*v[l];
       assert(!(z&(T.A[k][k]-1)));v[k]=(z&(m-1))/T.A[k][k];
    }
    A.push_back(v);
  }
  return A;
}
struct POdd {
 PS& P;int q,j;
 static constexpr int N=14,M=16384;
 static constexpr int a[7]={-2,-2,1,1,-1,-1,4};
 using V=RowU<N>;
 Tri<N> H{M};
 using R=RowU<7>;
 static const vector<R>& genus(int mask){
    static vector<R> buf[128];
    if(!buf[mask].empty())return buf[mask];
    int cover=0,seen=0;
    for(int i=0;i<7;i++)if(mask>>i&1)cover|=1<<label[i];
    int vals=0;
    for(int h=0;h<8;h++){
       int sg=0;for(int i=0;i<7;i++)if(mask>>i&1)sg|=sign(label[i],h)>0?1:2;
       if(sg==3)continue;
       seen++;
       for(int g=0;g<8;g++)if(sign(g,h)!=(sg==1?1:-1))vals|=1<<g;
    }
    int size=8/seen;
    Tri<7> T(256);
    for(int i=0;i<7;i++)if(vals>>label[i]&1){R r{};r[i]=1;T.add(r);}
    for(int h=0;h<8;h++){
       R x{},y{},z{},w{};
       for(int i=0;i<7;i++){
          int l=label[i],k=sign(l,h)*256/size;
          x[i]=k*((l&1)?-1:1)*((l&4)?-1:1);
          y[i]=(l&1)?2*k*((l&4)?-1:1):0;
          z[i]=(l&4)?2*k*((l&1)?-1:1):0;
          w[i]=(l&5)==5?4*k:0;
       }
       T.add(x);T.add(y);T.add(z);T.add(w);
    }
    buf[mask]=ker(T);return buf[mask];
 }
 POdd(PS& P):P(P),q(P.q),j(P.j){
    for(auto& r:P.out){
       int mask=0;for(int k=0;k<21;k++)if(r[k])mask|=1<<(k%7);
       for(auto& g:genus(mask)){
          V v{};for(int i=0;i<7;i++){
             v[i]=U(a[i])*r[14+i]*g[i];
             v[i+7]=U(a[i])*r[7+i]*g[i];
          }
          H.add(v);
       }
    }
 }
 int index(){
   int m=0;for(int i=0;i<N;i++)m+=ord2(H.A[i][i]);return m;
 }
 void constrain(Eql& A,Odd& L){
    for(auto& w:ker(H)){
       F o{},y{},b{};
       for(int i=0;i<7;i++){
          int k=(i+1)%7+1;
          int x=P.a[off+X12+i]/(D/q),v=P.a[off+Y12+i]/(D/q)*(i<6?2:1);
          auto r=radical_form(k);
          o=o-rem2(a[i]*(ll(w[i])*x+ll(w[7+i])*v),M)*odd_form(k);
          y=y+rem2(2*sign(5,label[i])*w[i+7],M)*r;
          b=b+rem2(2*w[i],M)*r;
       }
       L.eq(A,residue(o,M),residue(y,M),residue(b,M),0,m0/M);
    }
 }
};
}

namespace four120 {
// The nonzero orbits for the eighth lower rotation, restricted
// to induction columns. Each orbit is counted up to simultaneous sign.
struct Pair {
    using Vec=PS::Col;
    using OrbitCost=array<int,6>;
    using Bounds=array<int,28>;
    static constexpr int q=16,m=16*q*q;
    PS& P;
    int i,j;
    struct Orbit {
        Vec r{};
        int s=0;
        OrbitCost cost{};
        Bounds cap{};
        // For eight possible local character columns and the
        // 36 entries in the lower triangle of the compression.
        array<Z,288> sig{};
    };
    Orbit base;
    vector<Orbit> pool;
    OrbitCost goal{};
    Bounds rem{};
    bool exceptional=false,ordinary=false;
    int angular=0,separated=0,good=0,full=0;
    int eta(int k,int g)const{return sign(label[k],g);}
    // Divide by an element of valuation v, normalized so that
    // successive groups of four uniformizers are replaced by two.
    static Z shrink(Z z,int v){
        z=z.divide(v/4);
        for(int l=0;l<v%4;l++)z=(z*Z{1,1,1,1}).divide(1);
        return z;
    }
    void init(Orbit& x,bool induction){
        vector<int> H;
        Mat p{};
        F r{};
        if(induction){
            for(int g=0;g<8;g++){
                H.push_back(g);
                p[g]=P.S.S.C[g].divide(12);
                r[g]=4*q*(g==0)-q/2*(eta(i,g)+eta(j,g));
            }
        }else{
            P.X=x.r;
            p=P.eval(0);
            int mask=0;
            for(int k=0;k<21;k++)if(x.r[k])mask|=1<<(k%7);
            for(int g=0;g<8;g++){
                bool ok=true;
                for(int h:H){
                    int seen=0;
                    for(int k=0;k<7;k++)if(mask>>k&1)seen|=eta(k,g^h)>0?1:2;
                    if(seen!=3)ok=false;
                }
                if(ok)H.push_back(g);
                int v=x.r[i]*eta(i,g)+x.r[j]*eta(j,g);
                assert(!(v%4)); r[g]=v/4;
            }
            assert(int(H.size())==PS::size(mask));
        }
        int s=x.s=int(H.size());
        for(int h:H){
            int v=PS::sval(p[h]);assert(v<=23);
            Z inv=shrink(p[h],v).inv();
            int t=0;
            for(int k=0;k<8;k++){
                Z f=shrink(p[k^h],v)*inv;
                for(int a=0;a<8;a++)for(int b=0;b<=a;b++,t++)
                    x.sig[t]=x.sig[t]+f*U(r[a^h]*r[b^h]);
            }
        }
        if(induction)return;
        for(int k=0;k<2;k++){
            int d=k?j:i;
            x.cost[3*k]=s*x.r[d]*x.r[d];
            x.cost[3*k+1]=s*x.r[d]*x.r[14+d];
            x.cost[3*k+2]=s*x.r[d]*x.r[7+d];
        }
        for(int k=0;k<7;k++){
            int c=x.r[14+k],b=x.r[7+k];
            x.cap[k]=s*c*c; x.cap[7+k]=s*b*b;
            x.cap[14+k]=s*(2*c+b)*(2*c+b);
            x.cap[21+k]=s*(2*c-b)*(2*c-b);
        }
    }
    Pair(PS& P,int i,int j):P(P),i(i),j(j){
        assert(P.q==q&&P.bb[i]==q/2&&P.bb[j]==q/2);
        for(int k=0;k<2;k++){
            int d=k?j:i;
            goal[3*k]=128*P.aa[d]*P.bb[d];
            goal[3*k+1]=32*P.xx[d]*P.bb[d];
            goal[3*k+2]=-64*P.yy[d]*P.aa[d];
        }
        for(int k=0;k<7;k++){
            int u=P.max2[14+k],v=P.max2[7+k];
            int z=k==6?0:-16*P.xx[k]*P.yy[k];
            rem[k]=u; rem[7+k]=v;
            rem[14+k]=4*u+v+4*z; rem[21+k]=4*u+v-4*z;
        }
        init(base,true);
        for(auto& r:P.out)if(r[i]||r[j]){
            Orbit x; x.r=r;
            init(x,false);pool.push_back(x);
        }
        // Those costing something in the first mode come first.
        sort(pool.begin(),pool.end(),[](const Orbit& a,const Orbit& b){
            return a.cost>b.cost;
        });
    }
    vector<int> ids;
    bool valid()const{
        for(int t=0;t<288;t++){
            Z v=base.sig[t];
            for(int h:ids)v=v+pool[h].sig[t];
            if(!v.div(m))return false;
        }
        return true;
    }
    bool strong()const{
        for(auto& f:P.S.L)for(int k=0;k<8;k++){
            Z u=f[k]*4;
            for(int g=0;g<8;g++)if(eta(i,g)==eta(j,g))u=u-f[k^g];
            if(!u.div(16))return true;
        }
        return false;
    }
    bool multiple=false;
    void visit(){
        full++;
        if(!valid())return;
        good++;
        if(ids.size()==1){
            auto& x=pool[ids[0]];
            if(x.s==2&&abs(x.r[i])==4*q&&abs(x.r[j])==4*q){
                exceptional=true; angular++;
                if(i==2&&j>=4){
                    int z=0;
                    for(int k=0;k<7;k++)if(x.r[14+k]){
                        assert(abs(x.r[14+k])==q&&k>=2&&k<6);
                        z++;
                    }
                    assert(z==1);
                }
                return;
            }
        }
        if(i==4){
            ordinary=true;
            if(!multiple)return;
            bool odd=false;
            for(int id:ids)if(pool[id].r[11]%(2*q))odd=true;
            if(!odd)return;
            assert(ids.size()==2);
            int sum=0;
            for(int id:ids){
                auto& x=pool[id];auto& r=x.r;
                assert(x.s==4&&abs(r[4])==2*q&&abs(r[5])==2*q&&abs(r[11])==q);
                for(int k:{2,3,6,9,10,13,16,17,20})assert(!r[k]);
                sum+=r[11]*r[4];
            }
            assert(!sum);
            return;
        }
        // The separated case has a constant local character
        // on each of the two short supports.
        bool small=ids.size()==2;
        for(int id:ids){
            auto& x=pool[id];
            small&=x.s==2&&abs(x.r[i])+abs(x.r[j])==4*q&&(!x.r[i]||!x.r[j]);
            int nz=0;for(int k=0;k<7;k++)if(x.r[14+k])nz++;
            small&=nz==1;
        }
        if(small&&strong()){separated++;return;}
        ordinary=true;
    }
    void rec(int first,OrbitCost left,Bounds cap){
        int l=left[0]?0:3;
        if(!left[l]){visit();return;}
        for(int h=first;h<int(pool.size());h++){
            auto& x=pool[h];
            if(!x.cost[l]||x.cost[0]>left[0]||x.cost[3]>left[3])continue;
            auto u=left;
            for(int k=0;k<6;k++)u[k]-=x.cost[k];
            if((!u[0]&&(u[1]||u[2]))||(!u[3]&&(u[4]||u[5])))continue;
            bool ok=true;auto v=cap;
            for(int k=0;k<28;k++)if((v[k]-=x.cap[k])<0){ok=false;break;}
            if(!ok)continue;
            ids.push_back(h);rec(h,u,v);ids.pop_back();
            if(i==4&&ordinary&&!multiple)return;
        }
    }
    void solve(bool second=false){
        multiple=second;
        rec(0,goal,rem);
    }
};
}

namespace four120 {
constexpr int q4=16;
using Class=pair<int,F>;
vector<Class> classes(const Eql& A,const Odd& L){
    using namespace six120;
    vector<Class> out;
    for(F z:L.Z){
        bool ok=true;
        for(int i=24;i<=32;i++){
            U w=A.A[i][32];for(int h=i;h<32;h++)w+=z[h-24]*A.A[i][h];
            if(w&(m0-1))ok=false;
        }
        if(!ok)continue;
        for(int m:C.coarse[pack3(z)]){
            auto& t=C.masks[m]; if(t.sig!=0&&t.sig!=255)continue;
            auto it=C.H.find(pack4(normal(mul(z,t.inv,16),16)));
            if(it==C.H.end())continue;
            assert(it->second.size()==1);
            auto [a,b]=it->second.front();
            if(C.negative(mododd(prod(a,t.a),3),3,m,L.j)&&C.negative(mododd(prod(b,t.b),5),5,m,L.j))
                out.emplace_back(m,normal(z,16));
        }
    }
    return out;
}
// The subgroup given by character interpolation at three.
int group3(Class y,int j){
    using namespace six120;
    auto [m,z]=y;
    auto& t=C.masks[m];
    F w=normal(mul(z,t.inv,16),16);
    F a=C.H.at(pack4(w)).front().first;
    F v=mododd(prod(mododd(prod(a,t.a),3),powodd(rho,3*j,3)),3);
    int mask=0;
    for(int g=0;g<8;g++){
        F u=act(g,v);
        if(mododd(u+v,3)==F{}||mododd(u-v,3)==F{})mask|=1<<g;
    }
    return mask;
}
// Primitive sixteenth roots. Scale the single possible
// nonintegral row to v=1/2.
bool integral8(Space& S,const Basis& B){
    Mat f{};
    for(int g=0;g<8;g++){
        Z z=(root[1]-root[3])*2*sign(g,2);
        f[g]=z.strip(S.j)*S.S.q0[g];
    }
    if(!S.test(f)||S.S.apply(f,true))return true;
    for(auto x:B)for(int t=1;t<=32;t*=2){
        if(radical(x)[4]%(8*t))return true;
        x=times2(x,x,4096);
    }
    return false;
}
void primitive24(const Basis& B){
    Tri<2> T(1<<16);
    for(F x:B)for(int t=1;t<=32;t*=2){
        F z=radical(x);
        for(int h:{-1,1}){
            U k=T.m/(4*q4*t);
            T.add({U(z[6])*k,U(z[7])*h*k});
            T.add({0,2*U(z[7])*h*k});
        }
        x=times2(x,x,4096);
    }
    T.reduce();
    for(int u=0;u<=q4;u++)for(int v=0;v<=q4;v++){
        if(u*v&&(2*u*u>q4*q4||2*v*v>q4*q4))continue;
        if((T.A[0][0]*u+T.A[0][1]*v)%T.m||T.A[1][1]*v%T.m)continue;
        assert(!(u%(q4/2))&&!(v%(q4/2))&&(!u||!v||u==v));
    }
}

struct Final{
    Planes planes;
    Vac V;
    ll n[24]{};
    set<F> Z[6];
    Final():V(q4,Basis{},Gram(q4,Basis{},Rows<15>{}),3){
        planes.load("octmultifour.txt");
    }
    void shift(int f,int j,const vector<Class>& zs){
        for(auto& [mask,z]:zs){
            F r=radical(mul(z,prod(rho,rho),16));
            F a=r[4]*(basis[3]-3*x);
            F b=r[2+j]*(basis[3]-3*x);
            if(f&1)b=prod(b,basis[2]-2*one);
            if(f&4)b=prod(b,2*phi-one);
            if(six120::leading(a+b)/2==10&&six120::leading(a-b)/2==10)Z[f].insert(z);
        }
    }
    void shape(const Spec& a,int row){
        const int expected[3][17]={
          {4,2,2,4,0,4,0,4,0,2,2,2,2,0,4,0,-2},
          {4,4,0,2,2,0,4,4,0,4,0,4,0,-4,4,0,0},
          {4,4,0,2,2,2,2,2,2,4,0,4,0,-2,4,2,-2}};
        auto p=profile(a);
        for(int i=0;i<17;i++)assert(p[i]==64*expected[row][i]);
    }
    void tail(const Basis& B,Odd& L,const Spec& a){
        n[0]++;
        if(planes.excludes(a))return;
        n[1]++;
        Eql A=L.H;L.add(A,a);
        Stable H(a,L.j,V);Space S(4,H);assert(S.lambda()&&S.gamma());S.beta(A);
        assert(L.ok(A));
        PS P(a,4,L.j,S,B);P.rec(20,0);
        POdd R(P);R.constrain(A,L);
        if(!L.ok(A))return;
        n[2]++;
        auto zs=classes(A,L);if(zs.empty())return;
        n[3]++;
        bool fixed=true;
        for(auto y:zs)if(group3(y,L.j)&240)fixed=false;
        if(fixed&&planes.excludes(a,5)){n[4]++;return;}
        assert(a[off+T]==D&&a[off+Y5]==D);
        vector<int> ind;
        for(int i=2;i<6;i++)if(P.bb[i])ind.push_back(i);
        if(ind.size()==1){
            n[5]++;
            assert(ind[0]==2&&P.yy[2]==-16);shape(a,1);
            if(integral8(S,B))return;
            n[6]++;
            for(auto& [m,z]:zs){
                if(!(group3({m,z},L.j)&240)&&planes.excludes(a,5))continue;
                assert(m==373);
                Z[0].insert(z);
            }
            return;
        }
        assert(ind.size()==2);
        int i=ind[0],j=ind[1];
        if(i==4)shape(a,0);else if(j==3)shape(a,2);
        Pair Q(P,i,j);
        Q.solve();
        if(Q.exceptional){
            n[7]++;
            int f=label[i]^label[j];
            if(f!=4){
                assert(i==2&&(f==1||f==5));
                shift(f,j,zs);
            }else n[8]++;
        }
        if(Q.separated)n[9]++;
        if(!Q.ordinary)return;
        n[10]++;
        assert(i==4);
        assert(j==5&&!P.yy[i]&&!P.yy[j]);
        primitive24(B);
        assert(planes.excludes(a,24));
        L.eq(A,{},6*radical_form(6),{},16);
        if(!L.ok(A))return;
        n[12]++;
        for(auto& [m,z]:classes(A,L))assert(!(m&1));
        for(auto& w:P.out)if(w[11]%32)assert(abs(w[4])==32);
        Q.solve(true);
    }
    void report(){
        cout<<"Final tests";for(int k=0;k<13;k++)cout<<" "<<n[k];cout<<endl;
        cout<<"Projective";for(int k:{0,1,5})cout<<" "<<Z[k].size();cout<<endl;
    }
};
}

namespace fourunits {
using namespace unittrace120;
// The exponent search of octmultiunittrace, with the constant
// coefficient replaced by the character indexed by tag.
struct Sieve {
    int f,tag;
    int mask;
    set<Target> wanted;
    Exponents exponents;
    uint64_t tot[6]{};
    void add(F z){
        int index=0;while(eta[index]!=tag)++index;
        if(radical(mul(prod(rho,rho),z,16))[index]%16)return;
        bool found=false;
        for(int m:C.coarse[pack3(z)]){
            auto& v=C.masks[m];
            if(v.sig!=0&&v.sig!=255)continue;
            F w=normal(mul(z,v.inv,16),16);
            if(!C.H.count(pack4(w)))continue;
            F u=power(base_m(m,16),95,16);
            auto key=pack4(normal(mul(u,z,16),16));
            exponents.targets.insert(key);
            wanted.insert({m,key});
            found=true;
        }
        assert(found);
    }
    F odd(E7 a,int b,int p){
        F z=prod(rho,rho);
        for(int i=0;i<9;i++)if(mask>>i&1)z=mododd(prod(z,generators[i+2]),p);
        if(b)z=mododd(prod(z,prod(generators[7],generators[7])),p);
        for(int k=0;k<7;k++)z=mododd(prod(z,powodd(E[k],a[k],p)),p);
        return z;
    }
    static bool bad49(F v){
        if(tr(v)%49)return true;
        F inv=powodd(v,335,49);
        assert(mododd(prod(v,inv),49)==one);
        for(int g=1;g<8;g++){
            F t=act(g,v);
            if(tr(mododd(prod(mododd(prod(t,t),49),inv),49))%49)return true;
        }
        return false;
    }
    void end(E7 a,int b){
        F z=mul(base_m(mask,64),power(generators[7],2*b,64),64);
        for(int k=0;k<7;k++)z=mul(z,power(E[k],a[k],64),64);
        z=mul(z,prod(rho,rho),64);
        int i=0;while(eta[i]!=tag)++i;
        if(radical(z)[i]%64)return;
        ++tot[0];
        if(!f){
            if(tr(z)%32!=16)return;
            ++tot[1];
            F v=odd(a,b,49);assert(tr(v)%7==0);
            int h=0;
            for(int g=1;g<8;g++)if(mododd(v+act(g,v),7)==F{})h|=1<<g;
            assert(h==(1<<5));
            if(!(tr(v)%49))++tot[2];
            assert(bad49(v));
            return;
        }
        assert(f==5&&tag==2);
        bool valid=false;
        for(int n=0;n<16;n++)if(tr(mul(z,power(E[4],n,64),64))%32==16)valid=true;
        if(!valid)return;
        ++tot[1];
        for(int l=0;l<2;l++){
            int p=l?5:3;
            F v=odd(a,b,p*p);
            bool ok=false;
            for(int n=0;n<p;n++){
                F u=mododd(prod(v,powodd(E[4],n,p*p)),p*p);
                if(tr(u)%p)continue;
                if((mask>>l&1)&&!(radical(v)[7]%p)&&tr(u)%(p*p))continue;
                ok=true;
            }
            if(!ok)return;
            ++tot[2+l];
        }
        F v=odd(a,b,49);assert(radical(v)[7]%49==0);
        for(int n=0;n<21;n++){
            F w=mododd(prod(v,powodd(E[4],n,49)),49);
            assert(bad49(w));
        }
    }
    void search(int j,E7 a,int b){
        if(j==L){end(a,b);return;}
        auto& S=step[j];
        F u=S.eval(S.base[b],a);
        for(int i=0;i<int(S.shifts.size());i++){
            auto& v=S.scan[i];ll d=0;
            for(int h=0;h<8;h++)d+=ll(u[h])*v[h];
            if(d%S.p)continue;
            ++S.leaves;
            E7 y;for(int k=0;k<7;k++)y[k]=a[k]+S.shifts[i][k];
            search(j+1,y,b);
        }
    }
    static bool scalar_unit(F v,int p){
        if(v[0]%p==0)return false;
        for(int i=1;i<8;i++)if(v[i])return false;
        return true;
    }
    void frames(){
        for(int i=0;i<8;i++)for(int j=0;j<8;j++)gcd_sf[i][j]=gcd(sf[i],sf[j]);
        for(int j=0;j<L;j++){
            auto& s=step[j];
            if(s.shifts.empty())s.init(primes[j],j?step[j-1].q:period0);
            s.leaves=0;
            for(int t=0;t<int(s.shifts.size());t++){
                F a=s.eval(one,s.shifts[t]);
                for(int h=0;h<2;h++){
                    int k=h==0?tag:tag^(s.p==3?1:4);
                    F& v=s.tests[h][t];
                    for(int i=0;i<8;i++)v[i]=(a[i^k]*gcd_sf[i][i^k])%s.p;
                }
            }
        }
        for(int i=0;i<7;i++){
            int h=step[L-1].q[i];
            assert(normal(power(E[i],h,64),64)==one);
            assert(scalar_unit(powodd(E[i],h,49),7));
        }
        assert(normal(power(E[4],16,64),64)==one);
        for(int p:{3,5})assert(scalar_unit(powodd(E[4],p,p),p));
        assert(scalar_unit(powodd(E[4],21,49),7));
    }
    void run(int slope,int k,const set<F>& input){
        f=slope;tag=k;
        for(auto z:input){
            if(!f)add(z);
            else for(int n=0;n<period0[f-1];n++)
                add(normal(mul(z,power(E[f-1],n,16),16),16));
        }
        cout<<"Unit shifts "<<f<<" tag "<<tag<<" residues "<<wanted.size();
        if(wanted.empty()){cout<<endl;return;}
        exponents.run();frames();
        int last=-1;set<uint32_t> used;
        for(auto t:wanted){
            auto [m,key]=t;F b{};
            for(int i=0;i<8;i++)b[i]=key>>(4*i)&15;
            F z=normal(mul(b,base_m(m,16),16),16);
            uint32_t canon=pack4(z);
            for(int g=1;g<8;g++){
                F s=half(prod(act(g,rho),invrho));
                F w=normal(mul(act(g,z),prod(s,s),16),16);
                canon=min(canon,pack4(w));
            }
            if(!used.insert(canon).second)continue;
            if(m!=last){for(auto& s:step)s.setup(m);last=m;}
            mask=m;
            for(auto& [a,u]:exponents.by.at(key))search(0,a,u);
        }
        cout<<" orbits "<<used.size()<<" after primes "<<step[L-1].leaves<<" end";
        for(int i=0;i<4;i++)cout<<" "<<tot[i];cout<<endl;
    }
};
void check(const four120::Final& A){
    start();identities();
    Sieve().run(0,2,A.Z[0]);
    for(int f:{1,5})for(int k:{2,2^f})Sieve().run(f,k,A.Z[f]);
}
}

namespace four120 {
void proof(){
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,2);
    Final F;
    for(auto& B:c.O){
        auto v=c.search(B);
        if(v.empty())continue;
        Odd L(4,2,B);
        for(auto& a:v)F.tail(B,L,a);
    }
    c.report();F.report();
    assert(F.n[0]==6244&&F.n[1]==3144&&F.n[2]==2620);
    assert(F.n[5]==408&&F.n[6]==48&&F.n[10]==80&&F.n[12]==8);
    fourunits::check(F);
    cout<<"Excluded q=16, j=2."<<endl;
}
}
#ifndef OCTMULTIFOUR_INCLUDE
int main(){four120::proof();}
#endif
