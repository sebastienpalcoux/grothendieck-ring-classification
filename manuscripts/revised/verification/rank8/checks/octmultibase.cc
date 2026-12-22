// Dyadic lower bound for Q(sqrt(2), sqrt(3), sqrt(5)).
// Compile with c++ -O3 -std=c++17 octmultibase.cc -o octmultibase, assertions enabled.
#ifdef NDEBUG
#error "This verifier uses assertions."
#endif
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <cstdlib>
#include <set>
#include <tuple>
#include <vector>
using namespace std;
using ll=int64_t;
using F=array<int,8>;
using Basis=array<F,8>;
constexpr int precision=256;
int rem2(ll x, int m){return int(uint64_t(x)&(m-1));}
int invodd(int a,int m){
    assert(a%2);
    int x=1;
    for(int n=1;n<m;n*=2)x=rem2(ll(x)*(2-rem2(ll(a)*x,m)),m);
    return x;
}
int lowbit(int x){return x&-x;}
int ord2(int x){assert(x>0);int l=0;while(!(x&1)){x>>=1;l++;}return l;}
F one={1},x={0,1},phi={0,0,0,0,1},piK,zeta;
Basis basis;
array<Basis,8> table,autom;
F operator+(F a,F b){for(int j=0;j<8;j++)a[j]+=b[j];return a;}
F operator-(F a,F b){for(int j=0;j<8;j++)a[j]-=b[j];return a;}
F operator*(int k,F a){for(int& u:a)u*=k;return a;}
F residue(F a,int m){for(int& u:a)u=rem2(u,m);return a;}
F prod(F a,F b){
    F h{};
    for(int i=0;i<8;i++)if(a[i])
        for(int j=0;j<8;j++)if(b[j])h=h+(a[i]*b[j])*table[i][j];
    return h;
}
F mul(F a,F b,int m=precision){return residue(prod(a,b),m);}
F power(F a,int n,int m=precision){
    F v=one;
    for(;n;n/=2,a=mul(a,a,m))if(n%2)v=mul(v,a,m);
    return v;
}
F act(int g,F a){
    F v{};
    for(int i=0;i<8;i++)v=v+a[i]*autom[g][i];
    return v;
}
int tr(F a){return 2*(a[0]+2*a[2])+a[4]+2*a[6];} // trace divided by 4
int pairing(F a,F b){return tr(prod(a,b));}
F half(F a){for(int& n:a){assert(n%2==0);n/=2;}return a;}
bool scalar(F a){return (a[4]+a[5]+a[6]+a[7])%2==0;}
void prepare(){
    F P[7]={};
    for(int i=0;i<8;i++)basis[i][i]=1;
    for(int i=0;i<4;i++)P[i]=basis[i];
    for(int i=4;i<7;i++)P[i]=4*P[i-2]-P[i-4];
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){
        F v=P[i%4+j%4];int k=i/4+j/4;
        for(int l=0;l<4;l++){
            table[i][j][l]=k==1?0:v[l];
            table[i][j][l+4]=k==0?0:v[l];
        }
    }
    piK=x-one;
    for(int g=0;g<8;g++){
        F y=(g&1)?basis[3]-4*x:x;
        if(g&2)y=(-1)*y;
        F f=(g&4)?one-phi:phi;
        for(int j=0;j<4;j++){
            autom[g][j]=j?prod(autom[g][j-1],y):one;
            autom[g][j+4]=prod(autom[g][j],f);
        }
    }
    int c=1;
    while((1+15*c*c)%(4*precision))c+=4;
    F root2=basis[3]-3*x,root6=5*x-basis[3];
    zeta=residue(half(root2-c*prod(2*phi-one,root6)),precision);
    assert(power(zeta,4)==residue((-1)*one,precision));
    assert(residue(zeta-power(zeta,3),precision)==residue(root2,precision));
    int exponent[]={1,7,5,3,7,1,3,5};
    for(int g=0;g<8;g++){
        assert(residue(act(g,zeta),precision)==power(zeta,exponent[g]));
        for(int h=0;h<8;h++)for(F a:basis)
            assert(act(h,act(g,a))==act(g^h,a));
    }
}
// Local submodules containing q times the maximal order.
struct Lattice {
    int q;
    Basis a{};
    explicit Lattice(int q):q(q){for(int i=0;i<8;i++)a[i][i]=q;}
    bool contains(F v)const{
        for(int j=0;j<8;j++){
            int c=rem2(v[j],q),d=a[j][j];
            if(c%d)return false;
            if(c)for(int l=j+1;l<8;l++)v[l]-=c/d*a[j][l];
        }
        return true;
    }
    void normalize(){
        for(int j=1;j<8;j++)for(int i=0;i<j;i++){
            int c=a[i][j]/a[j][j];
            if(c)for(int h=j;h<8;h++)a[i][h]=rem2(a[i][h]-c*a[j][h],q);
        }
    }
    bool add(F v){
        bool changed=false;
        v=residue(v,q);
        for(int j=0;j<8;j++){
            int f=v[j];if(!f)continue;
            int d=a[j][j],l=lowbit(f);
            if(l<d){
                changed=true;
                int u=invodd(f/l,q);
                F t=residue(u*v,q);
                v=residue(a[j]-(d/l)*t,q);
                a[j]=t;
            }else v=residue(v-(f/d)*a[j],q);
        }
        if(changed)normalize();
        return changed;
    }
    int length()const{
        int n=0;
        for(int j=0;j<8;j++)n+=ord2(a[j][j]);
        return n;
    }
};
template<size_t n>using Row=array<int,n>;
template<size_t n>using Rows=vector<Row<n>>;
// A generating set for the row span modulo m in triangular form.
template<size_t n> Rows<n> echelon(Rows<n> W,int m){
    Rows<n> R(n);
    int i=0;
    for(int j=0;j<int(n);j++){
        int u=m,b=-1;
        for(int l=i;l<int(W.size());l++){
            int d=lowbit(rem2(W[l][j],m));
            if(d&&d<u){u=d;b=l;}
        }
        if(b<0){R[j][j]=m;continue;}
        swap(W[i],W[b]);
        auto& t=R[j];
        int r=invodd(rem2(W[i][j],m)/u,m);
        for(int l=j;l<int(n);l++)t[l]=rem2(ll(r)*W[i][l],m);
        assert(t[j]==u);
        ++i;
        for(int a=i;a<int(W.size());a++){
            int s=rem2(W[a][j],m)/u;
            if(s)for(int l=j;l<int(n);l++)W[a][l]=rem2(W[a][l]-ll(s)*t[l],m);
        }
        if(u>1){
            Row<n> z{};
            for(int l=j+1;l<int(n);l++)z[l]=rem2(ll(m/u)*t[l],m);
            W.push_back(z);
        }
    }
    return R;
}
int isqrt(ll n){
    assert(n>=0);
    ll y=0;
    for(ll d=1ll<<30;d;d/=2)if((y+d)*(y+d)<=n)y+=d;
    return int(y);
}
int ceilroot(ll n){int u=isqrt(n);return ll(u)*u==n?u:u+1;}
// The seven modes are 12,60,8,40,24,120,5.
using Seven=Row<7>;
struct Column {Seven k; F gamma,second;};
int valuation(F a){
    if(residue(a,2)==F{})return 4;
    int j=0;
    while(residue(mul(a,power(piK,3-j)),2)==F{})j++;
    return j;
}
vector<Column> columns(int q,int j,bool rot){
    vector<Column> out;
    int n=1;
    for(int h=0;h<6;h++)n*=q+1;
    for(int w=0;w<n;w++)for(int r=-q;r<=q;r+=2){
        if(!rot&&(2*r < -q||r>=q))continue;
        Seven k{};
        int t=w;
        for(int i=0;i<6;i++){k[i]=2*(t%(q+1))-q;t/=q+1;}
        k[6]=r;
        int f=rot?2:1;
        F u[2];
        bool good=true;
        for(int h=0;h<2;h++){
            int s=1-2*h;
            int a=4*(q+s*r),b=2*f*(k[0]+s*k[1]);
            int m=f*(k[2]+s*k[3]),l=f*(k[4]+s*k[5]);
            int c=m+l,d=l-m;
            int z=rot?16:8;
            if(a%z||b%z||c%z||d%z){good=false;break;}
            u[h]=residue((a/8)*one+(b/8)*power(zeta,2)
                  +(c/8)*zeta+(d/8)*power(zeta,3),precision);
            if(!rot&&valuation(u[h])!=j){good=false;break;}
        }
        if(!good)continue;
        F v=residue(act(4,u[1]),precision);
        F g=residue(prod(phi,u[0])+prod(one-phi,v),precision);
        assert(rot||valuation(g)==j);
        out.push_back({k,g,residue(u[0]+v,precision)});
    }
    return out;
}
bool test(const Basis& a,int q,const Column& C,const Column& B,bool translates){
    for(int g=0;g<(translates?8:1);g++)for(F z:a){
        F v=act(g,z),y=act(5,mul(v,v,2*q));
        if(pairing(v,C.gamma)%q||pairing(v,C.second)%q)return false;
        if((pairing(v,B.gamma)-pairing(y,C.gamma))%(2*q))return false;
        if((pairing(v,B.second)-pairing(y,C.second))%(2*q))return false;
    }
    return true;
}
using Pair=Row<14>; // k/q followed by l/q, scaled by 16
using M=Row<16>;    // t,a_12,b_12,...,r,v,1, scaled by 16
struct Orders {
    int q,j,h;
    F gamma;
    set<Basis> seen,orders;
    bool isotropic(F a,F b)const{return pairing(mul(a,gamma,q),b)%q==0;}
    void visit(const Lattice& L){
        if(!seen.insert(L.a).second)return;
        if(L.length()==h){orders.insert(L.a);return;}
        for(int mask=1;mask<256;mask++){
            F v{};
            for(int i=0;i<8;i++)if(mask>>i&1)v=v+L.a[i];
            if(residue(v,2)!=F{})continue;
            v=half(v);
            if(!scalar(v)||!isotropic(v,v))continue;
            bool ok=true;
            for(F y:L.a)if(!isotropic(v,y))ok=false;
            if(!ok)continue;
            Lattice K=L;assert(K.add(v)&&K.length()==L.length()-1);
            if(!K.contains(mul(v,v,q)))continue;
            for(F y:L.a)if(!K.contains(mul(v,y,q)))ok=false;
            if(ok)visit(K);
        }
    }
    Orders(int q,int j,int h,F gamma,Lattice L):q(q),j(j),h(h),gamma(gamma){
        Basis U;
        for(int g=0;g<8;g++)
            U[g]=half(mul(residue(act(g,gamma),2*q),power(piK,4-j),2*q));
        F b=power(U[0],6*q-1,q);
        assert(mul(U[0],b,q)==one);
        for(F u:U)L.add(mul(b,u,q));
        bool change=true;
        while(change){
            change=false;
            auto old=L.a;
            for(F a:old){
                if(!scalar(a))return;
                for(F b:old){
                    if(!isotropic(a,b))return;
                    change|=L.add(mul(a,b,q));
                }
            }
        }
        assert(L.length()>=h);
        visit(L);
    }
};
// Exact support bounds. We work at scale S, and round lower bounds down.
constexpr ll S=100000000;
constexpr Seven conductor={12,60,8,40,24,120,5},label={1,5,2,6,3,7,4};
int sign(int i,int j){
    int n=i&j;
    return ((n^(n>>1)^(n>>2))&1)?-1:1;
}
ll divide_down(ll a,ll b){
    assert(b>0);
    return a/b-(a%b<0);
}
ll minimum_ray(int d,int k,ll a,ll b,ll c){
    // Multiply a,b,c by the integral ray numerators (scale 30).
    ll best=0;
    auto take=[&](int p,int y,int z){
        best=min(best,p*a+y*b+z*c);
    };
    if(d%3==0){
        if(k<2){take(30,0,0);take(-30,0,0);take(0,0,45);take(0,0,-45);}
        else {take(0,60,0);take(0,-60,0);}
    }else{
        // First two coordinates X,Y at scale 2.
        int X=0,Y=0;
        if(d==5){
            X=k==0?2:k==1?-1:0;
            Y=k==3?2:-2;
        }else{
            int s=k%2?-1:1;
            if(k<2)X=2*s;
            else Y=(d==8?4:-4)*s;
        }
        int Z=(d==40?1:-1)*X;
        for(int u:{5,d==8?-1:-5}){
            take(3*u*X,3*u*Y,3*u*Z);
            take(-u*X,-u*Y,3*u*Z);
            assert((u*Z)%2==0||d==5);
            // At five, Z can be odd. With both signs of u, this
            // ray is redundant by mixing the first two at j=0.
            if(d!=5)take(0,0,-3*u*Z/2);
        }
    }
    assert(best<=0&&best>=-8000000000000LL);
    ll root=isqrt(ll(d)*1000000000000LL);
    return divide_down(best*1000000,30*root);
}
using Coeff=array<ll,7>;
struct Cut{
    ll base,t;
    array<array<ll,4>,7> ray;
    Cut(ll x,ll y,ll t,ll h,Coeff A={},Coeff B={}):base(x+y+t-(h+6)/7),t(t){
        for(int i=0;i<7;i++)base+=A[i]+B[i];
        for(int k=0;k<7;k++){
            ll a=x,b=y;
            for(int i=0;i<7;i++){
                a+=A[i]*sign(i+1,label[k]);
                b+=B[i]*sign(i+1,label[k]);
            }
            for(int j=0;j<4;j++)ray[k][j]=minimum_ray(conductor[k],j,a,b,h+t);
        }
    }
    ll lower(const Pair& X,const M* fixed=nullptr)const{
        ll sum=96*base;
        for(int k=0;k<6;k++){
            auto [p,q,u,v]=ray[k];
            int x=X[k],y=X[k+7],a=abs(x),b=abs(y);
            if(fixed){a=(*fixed)[2*k+1];b=(*fixed)[2*k+2];}
            else if(p+q<u+v)a=16-b;
            else b=16-a;
            sum+=3*((a+x)*p+(a-x)*q+(b+y)*u+(b-y)*v);
        }
        auto [p,q,u,v]=ray[6];
        int r=X[6],w=X[13],l=max({r,-2*r,w}),m=(16+w)/2;
        assert(l<=m&&w%2==0);
        auto odd=[&](int t){
            return 2*(t+2*r)*p+4*(t-r)*q+6*(m-t)*u+3*(16-w)*v;
        };
        sum+=fixed?odd((*fixed)[0]):min(odd(l),odd(m));
        return divide_down(sum,8*96)-1;
    }
};
vector<Cut> linear,pure_cuts;
array<vector<Cut>,21> mixed_cuts;
void prepare_cuts(){
    linear.emplace_back(2*S,S,0,0);
    int grid[][2]={{36,11},{12,0},{6,39},{6,3},{24,12},{39,0},{6,4}};
    for(auto& v:grid)linear.emplace_back(v[0]*S/4,v[1]*S/4,S,0);
    int mixed[][3]={{4,1,1},{6,1,1},{5,3,2},{2,0,0}};
    for(int i=0;i<7;i++)for(int j=0;j<3;j++){
        Coeff A{},B{};
        if(j==0)A[i]=S;
        else B[i]=(j==1?S:-S);
        for(auto& v:mixed)
            mixed_cuts[3*i+j].emplace_back(v[0]*S/2,v[1]*S/2,0,v[2]*S/2,A,B);
    }
    // x,y,t,r_1,...,r_7 at scale 10000.
    ll planes[][10]={
        {100049,65212,56049,10000,2500,10000,16500,7500,13500,11500},
        {135859,37000,56408,6000,17500,7000,11000,10000,11781,9219},
        {290000,216287,163700,20000,4216,8500,10500,14000,11000,7115},
        {137018,79359,78712,15000,3500,6500,14500,11000,16000,7500},
        {136376,79175,78712,11000,3000,9500,10025,11500,11500,12908},
        {395324,105000,107250,3000,21500,10000,8000,2500,15000,19500},
        {140826,116613,78712,5500,8000,7500,16386,5500,14899,14500},
        {156913,68279,78712,14500,14000,500,12000,13000,14000,8860},
        {252266,76283,119967,4859,12000,7000,27500,12500,5500,10500},
        {63209,54408,39929,9258,7500,7500,10500,10500,12094,12094},
        {184747,110369,33560,12804,6000,11500,8567,10000,10000,11366},
        {155918,107234,78712,8500,5500,7500,15000,7500,19500,8500},
        {151480,105352,78712,7000,5500,9000,18003,5500,16500,11500},
        {152168,152397,78712,5119,13500,4500,7500,10500,19500,11000},
        {183337,41000,69404,7000,15500,3500,11500,8000,15000,13000},
        {25386,71000,2841,8500,15500,2000,12500,17000,14500,5500},
        {153068,69834,78712,6500,9500,6000,10500,8500,20000,10000},
        {196060,40000,73537,7000,6000,9000,9000,9500,10000,19500}
    };
    for(auto& row:planes){
        Coeff A{},B{};
        for(int i=0;i<7;i++){
            ll z=row[3+i];
            A[i]=-z*z; B[i]=20000*z;
        }
        pure_cuts.emplace_back(10000*row[0],10000*row[1],10000*row[2],0,A,B);
    }
}
bool spectral(const Pair& X,const M* fixed=nullptr){
    if(linear[0].lower(X,fixed)>0)return false;
    ll lo=-100*S;
    for(int i=1;i<int(linear.size());i++)lo=max(lo,linear[i].lower(X,fixed));
    if(lo*7>S+7)return false;
    ll l=lo/10000-1;
    assert(l>=1100&&7*l<10000);
    if(!fixed){
        // E_* < 4, whereas the bound with mixed signs and l=.11 is > 4.
        ll energy=0;
        for(int i=0;i<7;i++){
            ll b[3]={-100*S,-100*S,-100*S};
            for(int j=0;j<3;j++)for(auto& c:mixed_cuts[3*i+j])
                b[j]=max(b[j],c.lower(X));
            if(b[1]+b[2]>0)return false;
            ll u=-min(b[1],b[2]);
            assert(b[0]>0&&u<2*S);
            energy+=(u*u+b[0]-1)/b[0];
        }
        assert(energy<4*S);
    }
    ll B=7*S-300000*l-12LL*isqrt(l*(10000-6*l)*S);
    for(auto& c:pure_cuts){
        ll upper=max(B+c.t*l/10000,S+(c.t+6)/7);
        if(c.lower(X,fixed)>upper+2)return false;
    }
    return true;
}
// The Gram congruences on the full columns. Coordinates multiplied by 4.
constexpr F rad={1,5,3,15,2,10,6,30},eta={0,4,1,5,2,6,3,7};
F radical(F a){
    F v{};
    for(int k=0;k<2;k++){
        F y{};
        for(int i=0;i<4;i++)y[i]=k?a[i+4]:2*a[i]+a[i+4];
        v[k]=2*y[0]+4*y[2]; v[2+k]=2*y[2];
        v[4+k]=y[1]+5*y[3]; v[6+k]=y[1]+3*y[3];
    }
    return v;
}
Rows<16> gram(const Basis& T){
    constexpr int modulus=1<<20;
    vector<pair<F,F>> W;
    for(F a:T){
        W.push_back({radical(2*a),F{}});
        W.push_back({radical((-1)*prod(a,a)),radical(act(5,a))});
    }
    Rows<16> R;
    for(auto& A:W)for(auto& B:W)for(int g=0;g<8;g++){
        ll u[8],v[8],w[8];
        for(int i=0;i<8;i++){
            ll f=sign(eta[i],g)*rad[i];
            u[i]=f*A.first[i]*B.first[i];
            v[i]=f*A.second[i]*B.second[i];
            w[i]=f*A.first[i]*B.second[i]+f*A.second[i]*B.first[i];
        }
        M row{};
        row[0]=rem2(4*u[1]+16*v[1],modulus);
        for(int i=2;i<8;i++){
            int d=i<4?4:8;
            row[2*i-3]=rem2((8/d)*u[i],modulus);
            row[2*i-2]=rem2((32/d)*v[i],modulus);
        }
        row[13]=rem2(4*u[1]+8*w[1],modulus);
        row[14]=rem2(-8*v[1],modulus);
        row[15]=rem2(8*(u[0]+v[0]+w[0]),modulus);
        R.push_back(row);
    }
    for(int i=13;i<16;i++){
        M r{};r[i]=1024;R.push_back(r);
    }
    auto H=echelon(R,modulus);
    // Every 1024 times a coordinate row belongs to the span.
    for(int i=0;i<16;i++){
        M r{};r[i]=1024;
        for(int j=i;j<16;j++){
            assert(r[j]%H[j][j]==0);
            int z=r[j]/H[j][j];
            for(int k=j;k<16;k++)r[k]=rem2(r[k]-ll(z)*H[j][k],modulus);
        }
        assert(r==M{});
    }
    return H;
}
struct Count {ll pairs=0,prelim=0,orders=0,masses=0,end=0;};
void assign_mass(Count& count,const Rows<16>& H,const Pair& X,M& V,int j=15){
    if(j<0){
        count.masses++;
        if(spectral(X,&V))count.end++;
        return;
    }
    int r=X[6],w=X[13],lo,hi;
    if(j>=13)lo=hi=j==15?16:j==13?r:w;
    else if(j==0){lo=max({r,-2*r,w});hi=(16+w)/2;}
    else if(j%2){lo=abs(X[j/2]);hi=16-V[j+1];}
    else {lo=abs(X[6+j/2]);hi=16-abs(X[j/2-1]);}
    ll value=0;
    for(int i=j+1;i<16;i++)value+=ll(H[j][i])*V[i];
    for(int v=lo;v<=hi;v++)if((value+ll(H[j][j])*v)%1024==0){
        V[j]=v;assign_mass(count,H,X,V,j-1);
    }
}
void run(int e,int j){
    Count count;
    int q=1<<e,h=4*e-j;
    Lattice L(q);
    L.add(one);
    for(F a:basis)L.add(mul(a,power(piK,h),q));
    auto C=columns(q,j,false),B=columns(q,j,true);
    map<Basis,Rows<16>> cache;
    for(auto& c:C){
        optional<Orders> orders;
        for(auto& b:B){
            Pair X{};
            bool ok=true;
            for(int i=0;i<7;i++){
                X[i]=16*c.k[i]/q;X[7+i]=16*b.k[i]/q;
                if(i<6&&abs(X[i])+abs(X[7+i])>16)ok=false;
            }
            if(!ok||max(2*X[6],-4*X[6])>16+X[13])continue;
            if(!test(L.a,q,c,b,false))continue;
            count.pairs++;
            if(!spectral(X))continue;
            count.prelim++;
            if(!orders)orders.emplace(q,j,h,c.gamma,L);
            for(auto& a:orders->orders)if(test(a,q,c,b,true)){
                count.orders++;
                if(!cache.count(a))cache.emplace(a,gram(a));
                M V{};
                assign_mass(count,cache.at(a),X,V);
            }
        }
    }
    cout<<e<<" "<<j<<" "<<count.pairs<<" "<<count.prelim<<" "<<count.orders
        <<" "<<count.masses<<" "<<count.end<<endl;
    assert(count.end==0);
}
int main(){
    prepare();
    prepare_cuts();
    cout<<"e j pairs preliminary orders masses survivors"<<endl;
    for(int e=1;e<=2;e++)for(int j=0;j<=3;j++)run(e,j);
    return 0;
}
