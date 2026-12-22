// The degree-eight field Q(2 cos(pi/8), sqrt(5)).
// Compile with c++ -O3 -std=c++17 oct80.cc -o oct80, assertions enabled.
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
F one={1},x={0,1},s={0,0,1},xp={0,0,0,1},phi={0,0,0,0,1};
Basis basis;
array<Basis,8> table;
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
    if(g%2)for(int i=0;i<4;i++){a[i]+=a[i+4];a[i+4]=-a[i+4];}
    for(int t=0;t<g/2;t++)
        for(int i:{0,4}){
            int v=a[i+1]; a[i+1]=-a[i+3];a[i+3]=v;
            a[i+2]=-a[i+2];
        }
    return a;
}
int neg(int g){return (8-(g&6))%8+g%2;}
int tr(F a){return 2*a[0]+a[4];} // trace divided by 4
int pairing(F a,F b){
    int v=0;
    for(int j=0;j<4;j++)v+=(j?2:1)*(a[j]*(2*b[j]+b[j+4])+a[j+4]*(b[j]+3*b[j+4]));
    return v;
}
F normed(F a,int q){return residue(invodd(a[0],q)*a,q);}
F rho=2*one+x;
array<F,7> units={phi,(-1)*one-s,one-xp,one+x,one+s-phi,xp-phi,x-phi};
F delta;
array<F,4> rhoj;
array<Basis,4> twist;
void prepare(){
    for(int i=0;i<8;i++)basis[i][i]=1;
    array<array<F,4>,4> P={{
        {one,x,s,xp},{x,2*one+s,x+xp,s},
        {s,x+xp,2*one,x-xp},{xp,s,x-xp,2*one-s}}};
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){
        F v=P[i%4][j%4];int k=i/4+j/4;
        for(int l=0;l<4;l++){
            table[i][j][l]=k==1?0:v[l];
            table[i][j][l+4]=k==0?0:v[l];
        }
        assert(tr(table[i][j])==pairing(basis[i],basis[j]));
    }
    delta=prod(2*phi-one,power(phi,3));
    // Verify unit norms and real sign rank.
    set<int> signs={0,255};
    for(F u:units){
        F y=one;int w=0;
        for(int g=0;g<8;g++){
            F a=act(g,u); y=prod(y,a);
            assert(a[5]==0&&a[6]==0&&a[7]==0);
            int b=1000*a[0]+1847*a[1]+1414*a[2]+765*a[3]+1618*a[4];
            assert(abs(b)>abs(a[1])+abs(a[2])+abs(a[3])+abs(a[4]));
            if(b<0)w|=1<<g;
        }
        assert(y==one||y==(-1)*one);
        auto before=signs;
        for(int v:before)signs.insert(v^w);
    }
    assert(signs.size()==256);
    for(int j=0;j<4;j++){
        rhoj[j]=power(rho,j);
        for(int g=0;g<8;g++){
            F v=prod(act(g,rho),prod(2*one-x,2*one+s));
            for(int& b:v){assert(b%2==0);b/=2;}
            assert(prod(v,rho)==act(g,rho));
            twist[j][g]=power(v,j);
        }
    }
}
template<class T>void dedup(vector<T>& a){
    sort(a.begin(),a.end());
    a.erase(unique(a.begin(),a.end()),a.end());
}
vector<F> classes(int q,int j){
    vector<F> W={normed(delta,q)};
    if(j%2)W.push_back(one);
    for(F v:units){
        F r=normed(power(v,6,q),q);
        while(r!=one){
            int n=W.size();W.reserve(2*n);
            for(int i=0;i<n;i++)W.push_back(normed(mul(r,W[i],q),q));
            dedup(W);r=normed(mul(r,r,q),q);
        }
    }
    return W;
}
Basis twists(F w,int j,int q){
    Basis U;
    for(int g=0;g<8;g++)U[g]=mul(twist[j][g],act(g,w),q);
    return U;
}
Basis ratios(F w,int j,int q){
    auto U=twists(w,j,q);
    F u=power(w,6*q-1,q);
    assert(mul(w,u,q)==one);
    for(auto& a:U)a=mul(a,u,q);
    return U;
}
// A projective residue modulo q cannot participate at precision r
// if one of the trace differences is already nonzero there and persists.
bool moment(F w,int j,int q,int r){
    F b=mul(w,rhoj[j]); int t=tr(b);
    if(t%q)return false;
    auto U=ratios(w,j,precision);
    for(int g=1;g<8;g++)for(int l=g;l<8;l++){
        int d=rem2(pairing(act(g,b),U[l])-t,precision);
        if(d%q)return false;
        if(d%r==0||d%(q*q)==0)continue;
        F z=mul(act(g,b),U[l]);
        F v=act(neg(g),z)+act(neg(l),z)-z-b;
        bool fixed=true;
        for(F a:basis)if(q*pairing(v,a)%(2*lowbit(d)))fixed=false;
        if(fixed)return false;
    }
    return true;
}
void bounds(){
    for(int j=0;j<4;j++){
        int q=(j==1||j==3)?8:16,n=0,f=0;
        auto W=classes(q,j);
        for(F w:W)if(moment(w,j,q,q)){
            n++;
            assert(!moment(w,j,q,64));
            if(moment(w,j,q,32))f++;
        }
        cout<<"moment "<<j<<' '<<q<<' '<<W.size()<<' '<<n<<' '<<f<<endl;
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
vector<F> canonical(vector<F> W,int j,int q){
    set<Basis> seen;vector<F> V;
    for(F w:W){
        Lattice a(q);
        for(F v:twists(w,j,q))a.add(v);
        if(seen.insert(a.a).second)V.push_back(w);
    }
    return V;
}
vector<F> reps(int j,int q){
    static map<pair<int,int>,vector<F>> cache;
    if(cache.count({j,q}))return cache.at({j,q});
    vector<F> W;
    if(q<=8){
        for(F w:classes(q,j))if(moment(w,j,q,q))W.push_back(w);
    }else{
        for(F w:reps(j,q/2))if(moment(w,j,q/2,q)){
            for(int z=0;z<128;z++){
                F y=w;
                for(int l=1;l<8;l++)y[l]+=((z>>(l-1))&1)*(q/2);
                if(moment(y,j,q,q))W.push_back(y);
            }
        }
    }
    return cache[{j,q}]=canonical(W,j,q);
}
struct OrderList {
    int j,e,q,h;
    F beta;
    set<Basis> seen,orders;
    OrderList(int j,int e):j(j),e(e),q(1<<e),h(4*e-3-j){}
    bool isotropic(F a,F b)const{return pairing(mul(a,beta,q),b)%q==0;}
    void visit(const Lattice& L){
        if(!seen.insert(L.a).second)return;
        if(L.length()==h){orders.insert(L.a);return;}
        for(int mask=1;mask<256;mask++){
            F v{};
            for(int i=0;i<8;i++)if(mask>>i&1)v=v+L.a[i];
            bool ok=true;
            for(int& c:v){if(c%2)ok=false;c/=2;}
            if(!ok||v[4]%2||!isotropic(v,v))continue;
            for(F y:L.a)if(!isotropic(v,y))ok=false;
            if(!ok)continue;
            Lattice K=L;assert(K.add(v)&&K.length()==L.length()-1);
            if(!K.contains(mul(v,v,q)))continue;
            for(F y:L.a)if(!K.contains(mul(v,y,q)))ok=false;
            if(ok)visit(K);
        }
    }
    void run(){
        auto W=reps(j,q);
        for(auto w:W){
            beta=mul(rhoj[j],w,q);
            Lattice L(q);
            for(F z:ratios(w,j,q))L.add(z);
            F u=power(x,h,q);
            for(F z:basis)L.add(mul(u,z,q));
            bool ok=true,change=true;
            while(change&&ok){
                change=false;
                auto old=L.a;
                for(F a:old){
                    if(a[4]%2)ok=false;
                    for(F b:old){
                        if(!isotropic(a,b))ok=false;
                        change|=L.add(mul(a,b,q));
                    }
                }
            }
            if(ok){
                assert(L.length()>=h);
                seen.clear();
                visit(L);
            }
        }
        cout<<"orders "<<j<<' '<<e<<' '<<W.size()<<' '<<orders.size()<<endl;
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
int sq(F a,int i){return a[i]*a[i]+a[i+1]*a[i+1];}
struct Box{
    F lo{},hi{};
    void range(int i,int a,int b){lo[i]=a;hi[i]=b;}
    void radius(int i,int b){range(i,-b,b);}
};
constexpr int width=40;
using L=Row<width>;
using Prior=array<F,4>;
struct Parity {
    int m,q,j;Rows<width> H;
    // The first seven coordinates are the mode variables, the last
    // coordinate gives the dependence on the trivial mode.
    F form(F a,int b)const{
        F r{};r[0]=b?2*a[4]:-a[4];
        if(!b)r[7]=q*a[0]+(q/2)*a[4];
        const int pos[]={0,3,1,4},negpos[]={0,5,2,6};
        for(int l=1;l<=3;l++){
            r[pos[l]]=b?0:2*a[l]+a[l+4];
            r[negpos[l]]=b?2*a[l+4]:-a[l+4];
        }
        return r;
    }
    Parity(const Basis& T,int q,int valuation,int j):q(q),j(j){
        m=q*(j?1<<j:4);
        Rows<width> W;
        for(int g=0;g<(j==4?1:8);g++)for(F a:T){
            F v=act(g,a);
            for(int b=0;b<2;b++){
                L r{};F t=v;
                for(int l=0;l<=j;l++){
                    F f=form(t,b);
                    int factor=j==0?4:l==j?1:1<<(j-l-1);
                    for(int i=0;i<8;i++)r[8*l+i]=factor*f[i];
                    t=act(1,mul(t,t,m));
                }
                W.push_back(r);
            }
        }
        // Integral numerators. For rotations the constant coefficients
        // of both numerators are even.
        for(auto p:{pair<int,int>{1,2},{3,5},{4,6}}){
            L r{};r[p.first]=r[p.second]=m/2;W.push_back(r);
        }
        if(j){
            L r{};r[0]=m/2;r[7]=(m/2)*(q/2);W.push_back(r);
        }else for(int h:{1,-1}){
            array<F,4> v={2*h*basis[0]+q*basis[7],basis[3]+h*basis[5],
                           basis[1]+h*basis[2],basis[4]+h*basis[6]};
            v[0]=v[0]-2*v[2];v[1]=v[1]-3*v[3];
            v[valuation][7]-=2;
            for(int t=0;t<=valuation;t++){
                L r{};for(int i=0;i<8;i++)r[i]=(m/4)*v[t][i];
                W.push_back(r);
            }
        }
        H=echelon(W,m);
    }
    template<class Emit>
    bool enumerate(int l,const Prior& prev,const Box& box,Emit emit)const{
        L z{};z[7]=l==0;
        for(int h=0;h<j;h++){
            int d=h==0?1:(l&(1<<(h-1)))?-1:1;
            for(int i=0;i<8;i++)z[8*(j-h)+i]=-d*prev[h][i];
        }
        F target{},a{};a[7]=z[7];
        for(int i=width-1;i>=0;i--){
            if(H[i][i]==m)continue;
            int v=0;
            for(int t=max(i,7);t<width;t++)v+=H[i][t]*z[t];
            if(i>=7){if(rem2(v,m))return false;}
            else target[i]=-v;
        }
        auto visit=[&](auto&& self,int i)->bool{
            if(i<0)return emit(a);
            int v=target[i],d=H[i][i];
            for(int t=i+1;t<7;t++)v-=a[t]*H[i][t];
            if(rem2(v,d))return false;
            int b=box.lo[i]+rem2(v/d-box.lo[i],m/d);
            for(a[i]=b;a[i]<=box.hi[i];a[i]+=m/d)
                if(self(self,i-1))return true;
            return false;
        };
        return visit(visit,6);
    }
};
Box cbox(int q){
    Box b;b.range(0,-q/4,q/2-1);
    for(int t=1;t<=6;t++)b.radius(t,q/4);
    return b;
}
Box vbox(int q,F x){
    Box b;b.range(0,max(2*x[0],-4*x[0])-q/2,q/2);
    for(int i:{1,2})b.radius(i,q/2-2*abs(x[i]));
    for(int i:{3,5})
        for(int t:{i,i+1})b.radius(t,q/2-ceilroot(4*sq(x,i)));
    return b;
}
// A row on t,a8,b8,a40,b40,a16,b16,a80,b80,r,v,1.
using GramRow=Row<12>;
constexpr int Q=1024;
constexpr int GM=1<<24;
int weight(int i,int g){
    int a=g/2,b=g%2,u=a%2?-1:1,w=b?-1:1,r=a%2?0:a?(-2):2;
    return array<int,6>{1,w,u,u*w,r,r*w}[i];
}
ll inner(F a,F b){
    ll z=0;
    for(int j=0;j<4;j++)
        z+=(j?2ll:1ll)*(a[j]*(2ll*b[j]+b[j+4])+a[j+4]*(ll(b[j])+3ll*b[j+4]));
    return z;
}
struct Gram {
    Rows<12> H;
    explicit Gram(const Basis& T){
        Rows<12> W;
        for(F a:T)for(int u=0;u<2;u++){
            F c=u?(-1)*prod(a,a):2*a,b=u?act(1,a):F{};
            array<F,6> C{},B{};
            for(int i=0;i<6;i++)for(int g=0;g<8;g++){
                C[i]=C[i]+weight(i,g)*act(g,c);
                B[i]=B[i]+weight(i,g)*act(g,b);
            }
            for(F z:T)for(int g=0;g<8;g++)for(int v=0;v<2;v++){
                F w=act(g,z);
                F e=v?(-1)*prod(w,w):2*w,f=v?act(1,w):F{};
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
                        int m=i<4?2:1;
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
// Integer upper estimates. Z is the scale for all spectral costs.
constexpr int Z=1<<20,cs=968757,sn=401272;
int up(ll a,int d){return int(a>0?(a+d-1)/d:a/d);}
int divroot(int a,int d,int f=1){
    assert(a>=0);
    static array<int,81> roots{};
    if(!roots[d])roots[d]=isqrt(ll(Z)*Z*d);
    return up(ll(f)*Z*a,roots[d]);
}
struct Complex {
    int re,im;
    int imag()const{return max(0,abs(im)-3);}
    int real()const{return re-3;}
};
Complex phase(F x,int i,int m,int q){
    return {m*(cs*x[i]+sn*x[i+1])/q,m*(sn*x[i]-cs*x[i+1])/q};
}
struct Constraints {
    int q;
    F x,y;
    int r,v;
    Complex u[2],w[2];
    array<int,9> mass{},lo{},hi{};
    Constraints(int q,F x,F y):q(q),x(x),y(y){
        r=2*Q*x[0]/q;v=2*Q*y[0]/q;
        lo[0]=max({r,-2*r,v});hi[0]=(Q+v)/2;mass[0]=hi[0];
        for(int i=0;i<4;i++){
            int l=i<=1?1+i:2*i-1;
            int a=i<=1?abs(x[l])*(4*Q/q):ceilroot(ll(sq(x,l))*(4*Q/q)*(4*Q/q));
            int b=i<=1?abs(y[l])*(2*Q/q):ceilroot(ll(sq(y,l))*(2*Q/q)*(2*Q/q));
            lo[1+2*i]=a;hi[1+2*i]=Q-b;
            lo[2+2*i]=b;hi[2+2*i]=Q-a;
            if(i>=2){
                u[i-2]=phase(x,l,4,q);
                w[i-2]=phase(y,l,2,q);
            }
        }
    }
    int five(int a,int b,int c)const{
        auto L=[=](int k){
            int v=a*k-2*b;
            return max(3*abs(v-c*k),abs(v+3*c*k)); // scaled by six
        };
        int t=mass[0];
        return up(ll(Z)*((2*r+t)*L(2)+2*(t-r)*L(-1)+18*b*(t-v)),18*Q);
    }
    // Unassigned masses are maximized subject to their separate
    // lower bounds and a+b <= 1.
    int linear(int i,int j,int R,int S)const{
        int h=2*i+1;
        int a=mass[h],b=mass[h+1];
        if(i<j){
            a=R>=S?hi[h]:lo[h];b=Q-a;
        }
        return up(ll(a)*R+ll(b)*S,Q);
    }
    int eight(int a,int b,int c,int j)const{
        int p=30*(a-c),n=-10*a-30*c,z=15*c;
        int U=max({p,n,z,-p/5,-n/5,-z/5}),L=min({p,n,z,-p/5,-n/5,-z/5});
        int X=4*Q*x[1]/q,Y=2*Q*y[1]/q;
        // Compute with no rounding on the mass coefficients.
        int A=j?((U-L>=80*b)?hi[1]:lo[1]):mass[1];
        int B=j?Q-A:mass[2];
        return up(ll(Z)*((A-X)*U-(A+X)*L+60*b*(B-Y)+20*b*(B+Y)),60*Q);
    }
    int complexcost(int a,int b,int c,int j,int i)const{
        int h=2*i+1;
        Complex X=u[i-2],Y=w[i-2];
        static int rt[8][4]{};
        if(!rt[a][c])rt[a][c]=ceilroot(ll(Z)*Z*(a*a+c*c));
        int d=rt[a][c];
        int best=linear(i,j,d,2*b*Z);
        if(i==2){
            int s=0;
            for(int z:{5,-1})for(auto p:{pair<int,int>{6,6},{-2,6},{0,-3}}){
                int t=(p.first*z-10)*a,y=(p.second*z-30)*c;
                s=max(s,t*t+y*y);
            }
            static int rt2[8][4]{};
            if(!rt2[a][c])rt2[a][c]=up(ceilroot(ll(Z)*Z*s),30);
            int R=rt2[a][c];
            int cost=linear(i,j,R,up(4ll*b*Z,3))
                     +up(-ll(a)*X.real()-2ll*b*Y.real(),3)+c*(X.im+3);
            best=min(best,cost);
        }
        if(i>=j&&c==0){
            auto part=[&](int m,Complex p){
                int t=m*(Z/Q),v=p.imag();assert(t>=v);
                int g=ceilroot(ll(t)*t-ll(v)*v);
                return i==2?up(2*g-p.real(),3):g;
            };
            best=min(best,a*part(mass[h],X)+2*b*part(mass[h+1],Y));
        }
        if(i>=j){
            // An amplitude meeting its mass fixes all summand phases.
            auto part=[&](bool sec){
                int h0=h+sec,l=2*i-1;
                int scale=(sec?2:4)*Q/q;
                int m=mass[h0];
                Complex p=sec?Y:X;
                int R=sec?2*b*Z:d;
                if(ll(m)*m!=ll(scale)*scale*sq(sec?y:x,l))return up(ll(m)*R,Q);
                int best0=0;
                for(int z:{5,i==2?-1:-5})for(auto v:{pair<int,int>{6,6},{-2,6},{0,-3}}){
                    int t=v.first*z*(sec?2*b:a),n=sec?0:v.second*z*c*(i==2?1:-1);
                    best0=max(best0,up(-ll(t)*p.re+ll(n)*p.im+3*(abs(t)+abs(n)),30));
                }
                return best0;
            };
            best=min(best,part(false)+part(true));
        }
        return best;
    }
    int cost(int a,int b,int c,int j)const{
        return divroot(five(a,b,c),5)+divroot(eight(a,b,c,j),8)
            +divroot(linear(1,j,Z*(a+c),2*Z*b),40)
            +divroot(complexcost(a,b,c,j,2),16,2)
            +divroot(complexcost(a,b,c,j,3),80,2);
    }
    // Common a=2,b=1 bound before fixing any masses.
    bool first()const{
        for(int i=0;i<9;i++)if(hi[i]<lo[i])return false;
        int h=divroot(five(2,1,0),5)+divroot(eight(2,1,0,4),8)+divroot(2*Z,40);
        for(int i=0;i<2;i++){
            int t=u[i].imag()+w[i].imag();assert(t<=Z);
            int v=ceilroot(ll(Z)*Z-ll(t)*t);
            h+=divroot(i?2*v:up(4*v-2*u[i].real()-2*w[i].real(),3),i?80:16,2);
        }
        return h+1>=3*Z;
    }
    bool passes(int j)const{
        for(auto [a,b,c]:{tuple<int,int,int>{2,1,0},{3,0,1},{0,1,0},{1,0,0},
                          {3,3,1},{3,1,1},{3,2,1},{2,1,1},{6,3,2},{4,1,1},
                          {3,1,0},{1,1,0},{4,3,1},{5,2,1},{5,3,1},{4,2,1}})
            if(cost(a,b,c,j)+up(ll(Z)*c,7)+1<Z*(a+b))return false;
        return true;
    }
    template<class Emit>
    void enumerate(const Gram& gram,Emit emit){
        constexpr int m=128*Q;
        const auto& H=gram.H;
        int a[9];
        for(int i=0;i<12;i++){
            int l=rem2(-ll(H[i][9])*r-ll(H[i][10])*v-ll(H[i][11])*Q,m);
            if(i>=9){if(l)return;}
            else a[i]=l;
        }
        auto visit=[&](auto&& self,int j)->void{
            int l=a[j];
            for(int i=j+1;i<9;i++)l=rem2(l-ll(mass[i])*H[j][i],m);
            int d=H[j][j];
            assert(d<=m);
            if(l%d)return;
            int end=j%2?Q-mass[j+1]:hi[j];
            int step=m/d;
            for(int b=end-rem2(end-l/d,step);b>=lo[j];b-=step){
                mass[j]=b;
                if(j%2&&!passes((j-1)/2))continue;
                if(j)self(self,j-1);
                else if(passes(0))emit();
            }
            if(j==0)mass[j]=hi[j];
        };
        visit(visit,8);
    }
};
struct Higher {
    int q;
    Parity p4,p8,p16;
    Higher(const Basis& T,int q,int j):q(q),p4(T,q,j,2),p8(T,q,j,3),p16(T,q,j,4){}
    bool check(const Constraints& z)const{
        const auto& m=z.mass;
        int u=2*m[0]-z.v;
        int d[4],rem[4];
        for(int i=0;i<4;i++){
            d[i]=m[2*i+1]-m[2*i+2];
            rem[i]=Q-m[2*i+1]-m[2*i+2];
        }
        Box B;
        B.range(0,-(q*(Q-2*u)/(2*Q)),q*u/(2*Q));
        for(int i=0;i<2;i++)B.radius(i+1,isqrt(ll(q)*q*rem[i]*rem[i]/(2*Q*Q)));
        for(int i=3;i<=6;i++)B.radius(i,q*rem[(i+1)/2]/Q);
        Prior prev={z.x,z.y};
        if(!p4.enumerate(0,prev,B,[](F){return true;}))return false;
        B.radius(0,q*(Q-u)/(2*Q));
        return p4.enumerate(1,prev,B,[&](F M){
            prev[2]=M;
            Box H=B;
            for(int i=0;i<2;i++)
                H.range(i+1,-(q*(rem[i]-d[i])/(2*Q)),q*(rem[i]+d[i])/(2*Q));
            return p8.enumerate(1,prev,H,[&](F A){
                Box J=H;
                J.radius(0,H.hi[0]-abs(A[0]));
                for(int i=0;i<2;i++){
                    if(q*d[i]%Q)return false;
                    int c=A[i+1]-q*d[i]/Q;
                    J.range(i+1,c,c);
                }
                return p8.enumerate(3,prev,J,[&](F C){
                    int t=(Q-u)*rem[1];
                    Box K;
                    K.radius(0,isqrt(ll(q)*q*t/(4*Q*Q)));
                    K.radius(1,0);
                    K.radius(2,isqrt(ll(q)*q*t/(2*Q*Q)));
                    for(int l:{1,3,5,7}){
                        for(int i=3;i<=6;i++){
                            int h=(i+1)/2;
                            int c=((i%2==1)==(l==1||l==7))?(l<5?d[h]:-d[h]):0;
                            K.range(i,-(q*(2*rem[h]-c)/(2*Q)),q*(2*rem[h]+c)/(2*Q));
                        }
                        prev[3]=(l%4==1?A:C);
                        if(!p16.enumerate(l,prev,K,[](F){return true;}))return false;
                    }
                    return true;
                });
            });
        });
    }
};
// Independent linear constraints on beta and gamma at precision 2^11.
struct TraceTest {
    int j,q,m;
    vector<F> candidates;
    TraceTest(int j,int q):j(j),q(q),m(min(8,q)){
        for(F v:classes(m,j))if(moment(v,j,m,q))
            candidates.push_back(mul(v,rhoj[j],m));
    }
    bool check(const Basis& T,const Constraints& z)const{
        constexpr int N=2048;
        using R=Row<25>;
        Rows<25> W;
        auto add=[&](F v,int pos,int scale){
            R r{};
            for(int i=0;i<8;i++)r[i+pos]=v[i]*scale;
            W.push_back(r);
        };
        for(int pos:{0,8}){
            R r{};r[pos]=2;r[pos+4]=1;r[24]=-q;W.push_back(r);
        }
        for(F a:T)for(int g=0;g<8;g++){
            F y=act(g,a),yy=prod(y,y);
            R r{},s{};
            for(int i=0;i<8;i++){
                int p=pairing(y,basis[i]),b=pairing(yy,basis[i]);
                r[8+i]=(N/q)*p;
                s[i]=(N/(2*q))*p;
                s[8+i]=-(N/(2*q))*b;
            }
            W.push_back(r);W.push_back(s);
        }
        for(int l=0;l<2;l++){
            int pos=l?0:8;
            F A=l?z.y:z.x;
            for(int t=0;t<4;t++){
                int a=z.mass[2*t+1+l];
                if(t<2){
                    if(!a)add((t?0:2)*basis[2]+basis[6],pos,1);
                    continue;
                }
                int b=2*t-1;
                F u=(t==2?2:0)*basis[1]+basis[5];
                F v=(t==2?2:0)*basis[3]+basis[7];
                if(!a){add(u,pos,1);add(v,pos,1);continue;}
                int k=(l?2:4)*Q/q;
                if(k*k*sq(A,b)==a*a){
                    int d=gcd(A[b],A[b+1]);
                    add((A[b+1]/d)*u-(A[b]/d)*v,pos,1);
                }
            }
        }
        for(int l=0;l<8;l++){
            R r{};r[8+l]=N/m;r[16+l]=-N/m;W.push_back(r);
        }
        auto H=echelon(W,N);
        for(F v:candidates){
            for(int u=1;u<m;u+=2){
                bool ok=true;
                for(int j=24;j>=16;j--){
                    ll h=ll(u)*H[j][24];
                    for(int i=j;i<24;i++)h+=v[i-16]*H[j][i];
                    if(rem2(h,N)){ok=false;break;}
                }
                if(ok)return true;
            }
        }
        return false;
    }
};

// At the last rows use a center 1 + i h/20 for the first multiplier
// at sixteen, in the bound with weights (3,0,1).
bool third_lower(const Constraints& z,int h,int goal){
    int r=0;
    for(int e:{5,-1})for(auto p:{pair<int,int>{6,6},{-2,6},{0,-3}}){
        int a=e*p.first*6-60,b=2*e*p.second-3*h;
        r=max(r,a*a+b*b);
    }
    int cost16=up(ceilroot(ll(Z)*Z*r),60);
    int g=up(ll(z.mass[5])*cost16,Q)-z.u[0].real()+up(ll(h)*(z.u[0].im+3),20);
    int val=divroot(z.five(3,0,1),5)+divroot(z.eight(3,0,1,0),8)
        +divroot(z.linear(1,0,4*Z,0),40)+divroot(g,16,2)
        +divroot(z.complexcost(3,0,1,0,3),80,2);
    return 1000ll*(4*Z-val-1)>8ll*goal*Z;
}
array<int,4> cases{};
void finish(int j,int e,const Constraints& z){
    auto m=z.mass;
    assert(j==0&&m[6]==0);
    if(e==4){
        assert(m[1]==0&&m[2]==Q&&m[3]>=Q/2&&m[4]<=Q/2);
        assert(m[5]==Q&&m[7]==Q&&m[8]==0);
        assert(z.r<=-Q/8);
        cases[0]++;return;
    }
    assert(e==5&&z.r==-7*Q/16);
    assert(m[1]==Q/2&&m[2]==Q/2&&m[7]==Q/2&&m[8]<=Q/2&&m[4]<=Q/2);
    if(m[5]==3*Q/4){
        assert(m[3]==Q&&m[4]==0);
        assert(third_lower(z,5,128));
        cases[1]++;
    }else if(m[3]==Q/2){
        assert(m[5]==Q&&third_lower(z,9,134));
        cases[2]++;
    }else{
        assert(m[3]==Q&&m[5]==Q&&z.x[1]==-2);
        assert(third_lower(z,20,135));
        cases[3]++;
    }
}

void trial(const OrderList& o){
    int q=o.q,nc=0,nv=0,pass=0,nmass=0,nhigher=0,ntrace=0;
    TraceTest trace(o.j,q);
    for(const auto& T:o.orders){
        Parity C(T,q,o.j,0),V(T,q,o.j,1);
        optional<Gram> gram;
        optional<Higher> high;
        C.enumerate(0,{},cbox(q),[&](F x){
            if(max(sq(x,3),sq(x,5))*16>q*q)return false;
            nc++;
            V.enumerate(0,{x},vbox(q,x),[&](F y){
                for(int i:{3,5}){
                    int u=4*sq(x,i),v=sq(y,i),r=q*q/4-u-v;
                    if(r<0||r*r<4*u*v)return false;
                }
                nv++;
                Constraints z(q,x,y);
                if(!z.first()||!z.passes(4))return false;
                pass++;
                if(!gram)gram.emplace(T);
                z.enumerate(*gram,[&](){
                    nmass++;
                    if(!high)high.emplace(T,q,o.j);
                    if(!high->check(z))return;
                    nhigher++;
                    if(!trace.check(T,z))return;
                    ntrace++;
                    finish(o.j,o.e,z);
                });
                return false;
            });
            return false;
        });
    }
    cout<<"rows "<<o.j<<' '<<o.e<<' '<<nc<<' '<<nv<<' '<<pass<<' '
        <<nmass<<' '<<nhigher<<' '<<ntrace<<endl;
}
int main(){
    static_assert(1414213ll*1414213<2000000000000ll&&1414214ll*1414214>2000000000000ll);
    static_assert(4000000ll*cs*cs<3414213ll*Z*Z&&4000000ll*(cs+1)*(cs+1)>3414214ll*Z*Z);
    static_assert(4000000ll*sn*sn<585786ll*Z*Z&&4000000ll*(sn+1)*(sn+1)>585787ll*Z*Z);
    prepare();
    bounds();
    for(int j=0;j<4;j++)for(int e=1;e<=5;e++)
        if(4*e>3+j){OrderList o(j,e);o.run();trial(o);}
    assert((cases==array<int,4>{64,4,4,2}));
    cout<<"terminal";for(int n:cases)cout<<' '<<n;cout<<endl;
    return 0;
}
