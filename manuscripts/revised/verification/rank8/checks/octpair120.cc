// The octic conductor 120 fields containing Q(zeta_15)^+.
// Compile with optimization and run as a child of octpair120.py.
#ifdef NDEBUG
#error "This verifier requires assertions."
#endif
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using ll=int64_t;
using V=array<int,8>;
using H=array<V,8>;
using F=array<int,5>;
using Cut=array<ll,15>;
using Rows=vector<V>;
int d,fo;
V one={1,1,1,1},rad={0,0,0,0,1,1,1,1};
H id,Gram,Fourier;
array<H,8> mtab;
vector<Cut> cuts;

int bit(int x){return x&-x;}
int rem(ll x,int m){return int(uint64_t(x)&(m-1));}
int inv(int a,int m){
    a=rem(a,m);
    assert(a%2);
    int x=1;
    for(int j=1;j<m;j*=2)x=rem(ll(x)*(2-rem(ll(x)*a,m)),m);
    return x;
}
int plusg(int i,int j){return (i+j-2*(i&j&1))%8;}
int neg(int i){return (8-i+2*(i&1))%8;}
V trn(V a,int j){
    V b;
    for(int i=0;i<8;i++)b[(i&4)+((i+j/2)%4)]=((j&1)&&i>=4)?-a[i]:a[i];
    return b;
}
V operator+(V a,V b){for(int i=0;i<8;i++)a[i]+=b[i];return a;}
V operator*(int c,V a){for(int&i:a)i*=c;return a;}
V mod(V a,int m){for(int&i:a)i=rem(i,m);return a;}
int trace(V a){return accumulate(a.begin(),a.begin()+4,0);}
ll dot(V a,V b){
    ll t=0;
    for(int i=0;i<8;i++)t+=ll(a[i])*b[i];
    return t;
}
V gram(V a){
    V x;
    for(int i=0;i<8;i++)x[i]=int(dot(Gram[i],a));
    return x;
}
ll pairtr(V a,V b){return dot(gram(a),b);}
V mul(V a,V b,int m){
    array<ll,8> t{};
    for(int i=0;i<8;i++)if(a[i])for(int j=0;j<8;j++)if(b[j]){
        ll c=ll(a[i])*b[j];
        for(int k=0;k<8;k++)t[k]+=c*mtab[i][j][k];
    }
    V x;
    for(int i=0;i<8;i++)x[i]=rem(t[i],m);
    return x;
}
V inverse(V a,int m){
    assert(rem(trace(a),2)==0);
    V v=mod(a,2);
    assert(mul(a,v,2)==one);
    for(int n=1;n<m;n*=2)v=mul(v,2*one+(-1)*mul(a,v,m),m);
    assert(mul(a,v,m)==one);
    return v;
}
V normed(V a,int m){return mod(inv(a[0],m)*a,m);}
// Upper triangular reduction of rows modulo m, retaining the relation
// (m/pivot) times a new pivot even when it has a nonzero tail.
template<size_t N>struct Tri {
    using Row=array<int,N>;
    array<Row,N> rows{};
    int m;
    explicit Tri(int modulus):m(modulus){
        for(size_t i=0;i<N;i++)rows[i][i]=m;
    }
    bool put(Row x){
        bool changed=false;
        for(size_t j=0;j<N;j++){
            int f=rem(x[j],m);
            if(!f)continue;
            auto& a=rows[j];
            int b=a[j],p=bit(f);
            if(p<b){
                int u=inv(f/p,m);
                for(size_t i=j;i<N;i++){
                    int v=rem(ll(u)*x[i],m);
                    x[i]=rem(a[i]-ll(b/p)*v,m);
                    a[i]=v;
                }
                changed=true;
            }else for(size_t i=j+1;i<N;i++)x[i]=rem(x[i]-ll(f/b)*a[i],m);
        }
        return changed;
    }
    void canonical(){
        for(size_t j=1;j<N;j++)for(size_t i=0;i<j;i++){
            int t=rows[i][j]/rows[j][j];
            if(t)for(size_t k=j;k<N;k++)
                rows[i][k]=rem(rows[i][k]-ll(t)*rows[j][k],m);
        }
    }
};
H span(V x,int m){
    Tri<8> t(m);
    for(int i=0;i<8;i++)t.put(trn(x,i));
    t.canonical();
    return t.rows;
}
bool contains(H const& a,V x,int m){
    for(int j=0;j<8;j++){
        int t=rem(x[j],m),p=a[j][j];
        if(t%p)return false;
        if(t)for(int k=j+1;k<8;k++)x[k]=rem(x[k]-(t/p)*a[j][k],m);
    }
    return true;
}
int index2(H const&a){
    int s=0;
    for(int i=0;i<8;i++){
        int x=a[i][i];
        assert(x>0 && bit(x)==x);
        for(;x>1;x/=2)s++;
    }
    return s;
}

struct Input {
    vector<tuple<int,int,V>> cls;
    vector<pair<int,V>> units;
    void read(int expected){
        int n,k;cin>>d>>n>>k;assert(d==expected);
        fo=d==2?6:7;
        for(int i=0;i<8;i++)for(int j=0;j<8;j++){
            for(int&x:mtab[i][j])cin>>x;
            Gram[i][j]=trace(mtab[i][j]);
        }
        for(int i=0;i<8;i++){
            id[i][i]=1;
            assert(mul(one,id[i],32)==id[i]);
            for(int j=0;j<6;j++){
                int h=((j/2)*(i/2))%4;
                Fourier[j][i]=((j&i&1)?-1:1)*(h==0?1:h==2?-1:0);
            }
        }
        cls.resize(n);units.resize(7);cuts.resize(k);
        for(auto&[j,s,v]:cls){
            cin>>j>>s;
            for(int&x:v)cin>>x;
        }
        for(auto&[s,v]:units){
            cin>>s;
            for(int&x:v)cin>>x;
        }
        for(auto&l:cuts)for(auto&x:l)cin>>x;
        assert(cin);
    }
};
V beta(V a,int j,int q){
    return j?mul(rad,a,q):mod(a,q);
}
bool moments(V a,int j,int q){
    V b=beta(a,j,q);
    if(rem(trace(b),q))return false;
    V v=inverse(a,q);
    H t;
    for(int i=0;i<8;i++)t[i]=gram(trn(b,i));
    for(int i=1;i<8;i++){
        V u=mul(v,trn(a,i),q);
        for(int k=i;k<8;k++)if(rem(dot(u,t[k]),q))return false;
    }
    return true;
}
struct Rep {V w;int flags;};
using Reps=map<H,Rep>;
void save(Reps&z,V a,int j,int q,int flags){
    if(!moments(a,j,q))return;
    if(j&&q>=16)assert(mod(a,2)==one+rad);
    H t=span(a,q>>j);
    auto i=z.emplace(t,Rep{a,0}).first;
    i->second.flags|=flags;
}
array<Reps,8> weights(Input const&inp,int j){
    array<Reps,8> w;
    set<pair<V,int>> s;
    for(auto const&[a,b,v]:inp.cls)if(a==j)s.emplace(v,b);
    for(auto [t,u]:inp.units)while(u!=one||t){
        auto r=s;
        for(auto const&[v,h]:r)s.emplace(normed(mul(v,u,16),16),h==4?4:h^t);
        u=normed(mul(u,u,16),16);t=0;
    }
    for(auto const&[v,mask]:s)for(int e=1+j;e<=4+j;e++)
        save(w[e],v,j,1<<e,1<<mask);
    for(int e=5+j;e<=7;e++){
        int q=1<<e;
        for(auto const&[t,r]:w[e-1])for(int i=0;i<128;i++){
            V v=mod(r.w,q>>(j+1));
            for(int l=1;l<8;l++)if((i>>(l-1))&1)v[l]+=q>>(j+1);
            save(w[e],v,j,q,r.flags);
        }
    }
    assert(w[7].empty());
    return w;
}

// Inequality from the three rotations. Costs are upper rounded at 10^-10.
constexpr ll tol=64;
bool coarse(F const&x,const F* y,int q){
    for(auto const&c:cuts){
        ll z=(c[0]+tol)*q;
        for(int a=0;a<2;a++){
            z+=c[9+a]*x[2*a+1];
            int v=y?(*y)[2*a+1]:q;
            assert(c[1+a]>=0);
            z+=(c[1+a]*(q+v))/2+c[11+a]*v;
            if(!y)z+=q*max(0LL,static_cast<long long>(-c[1+a]-2*c[11+a]));
        }
        for(int a=0;a<3;a++){
            int X=x[2*a],Y=y?(*y)[2*a]:0;
            ll h=c[3+2*a],l=c[4+2*a];
            z+=h*abs(X)+l*abs(Y);
            if(a==0){
                z+=c[13]*X+c[14]*Y;
                if(!y)l+=abs(c[14]);
            }
            z+=(q-abs(X)-abs(Y))*max(h,l);
        }
        if(z<0)return false;
    }
    return true;
}
int eps(){return d==2?1:-1;}
int root15(int m){
    for(int x=1;x<m*4;x+=4)if(rem(15LL*x*x+1,m)==0)return x;
    assert(false);return 0;
}
V multalpha(V a,int m){
    if(d==2)return a;
    V h={1,-1,1,-1};
    return mul(3*root15(m)*h,a,m);
}
V dualrow(V a,int j,int q){
    V b{};
    for(int i=0;i<4;i++)b[i]=(d==6&&i%2?-1:1)*a[i+4];
    b=multalpha(b,q);
    int t=inv(d/2,q);
    V v;
    for(int i=0;i<4;i++){
        int z=rem(b[i]*t,q);
        if(!j)v[i]=a[i],v[4+i]=z;
        else v[i]=z,v[4+i]=rem((a[i]/2)*t,q);
    }
    return v;
}
F eigen(V a){
    return {4*(a[4]+2*a[5]+a[6]),a[0]-a[2],4*(a[4]-a[6]),
            a[0]-2*a[1]+a[2],4*(a[4]-2*a[5]+a[6])};
}
struct List {V c;vector<V> rows;};
using Lists=map<H,List>;
Lists initial(int j,int q){
    Lists out;
    int r=q/4;
    for(int h=-q+1-j;h<=q;h+=2)for(int l=1-j;l<=3*q/8;l+=2){
        int t=q-h-2*l;
        if(h-t < -q/2 || h-t>q)continue;
        for(int a=-r;a<=r;a++)for(int b=-r;b<=r;b++)for(int c=-r;c<=r;c++){
            if(j&&!(a&b&c&1))continue;
            if(abs(a+c)+2*abs(b)>r || abs(a-c)>r)continue;
            V z={h,l,t,l,a,b,c,b};
            F x=eigen(z);
            if(!coarse(x,nullptr,q))continue;
            V v=dualrow(z,j,q);
            if(!moments(v,j,q))continue;
            H u=span(v,q>>j);
            auto it=out.emplace(u,List{v,{}}).first;
            it->second.rows.push_back(z);
        }
    }
    return out;
}

using Orders=map<H,map<V,int>>;
struct Extend{
    int j,q,h;
    H g;
    map<pair<H,H>,set<H>> cache;
    bool scalar(V a){
        for(int i=1;i<4;i++)if((a[0]^a[i])&1)return false;
        return true;
    }
    bool ortho(V a,V b){
        ll z=0;
        for(int i=0;i<8;i++)if(a[i])z+=ll(a[i])*dot(g[i],b);
        return !rem(z,q);
    }
    void enlarge(H const&L,int gap,set<H>&out,set<H>&seen){
        if(!seen.insert(L).second)return;
        if(!gap){out.insert(L);return;}
        for(int i=1;i<256;i++){
            V v{};
            for(int k=0;k<8;k++)if((i>>k)&1)v=v+L[k];
            int u=0;
            for(int&x:v){u|=x;x=rem(x/2,q);}
            if(u&1||!scalar(v)||!ortho(v,v))continue;
            bool ok=true;
            for(auto const&a:L)if(!ortho(v,a))ok=false;
            if(!ok)continue;
            Tri<8> t(q);t.rows=L;
            assert(t.put(v));t.canonical();
            assert(index2(t.rows)==h+gap-1);
            if(!contains(t.rows,mul(v,v,q),q))continue;
            for(auto const&a:L)if(!contains(t.rows,mul(a,v,q),q)){ok=false;break;}
            if(ok)enlarge(t.rows,gap-1,out,seen);
        }
    }
    void append(Rep const&r,List const&l,Orders&out){
        V v=inverse(r.w,q);
        Tri<8> t(q);
        for(int i=0;i<8;i++){
            t.put(mul(trn(r.w,i),v,q));
            t.put(mul(trn(l.c,i),v,q));
            if(j||i>=4)t.put((q/2)*id[i]);
        }
        while(true){
            H u=t.rows;
            bool change=false;
            for(int i=0;i<8;i++){
                if(!scalar(u[i]))return;
                for(int k=i;k<8;k++){
                    if(!ortho(u[i],u[k]))return;
                    if(t.put(mul(u[i],u[k],q)))change=true;
                }
            }
            if(!change)break;
        }
        t.canonical();
        int gap=index2(t.rows)-h;
        if(gap<0)return;
        Tri<8> y(q);
        for(auto a:t.rows)y.put(mul(r.w,a,q));
        y.canonical();
        auto [b,added]=cache.emplace(make_pair(t.rows,y.rows),set<H>{});
        if(added){
            set<H> seen;
            enlarge(t.rows,gap,b->second,seen);
        }
        V w=beta(r.w,j,q);
        bool fixed=rem(w[0]-w[2],q)==0 && rem(w[1]-w[3],q)==0;
        for(auto const&u:b->second){
            auto&L=out[u];
            for(V c:l.rows)if(fixed||eigen(c)[1]!=q)L[c]|=r.flags;
        }
    }
    Orders build(Reps const&weights,Lists const&lists,int value,int e){
        j=value;q=1<<e;h=4*e-2-2*j;
        Orders out;
        for(auto const&[_,r]:weights){
            V b=gram(beta(r.w,j,q));
            for(int i=0;i<8;i++)for(int k=0;k<8;k++)g[i][k]=rem(dot(b,mtab[i][k]),q);
            for(auto const&[__,l]:lists)append(r,l,out);
        }
        return out;
    }
};

// Matrix on the induction columns. The six variables are the
// five spectral numerators and the constant numerator q or zero.
int four[4][3]={{1,2,1},{1,0,-1},{1,-2,1},{1,0,-1}};
template<int j> struct Columns{
    static constexpr int n=6*(j+1);
    using L=array<int,n>;
    int m;
    array<L,n> a;
    Columns(H const&T,int q){
        m=(8*q)<<j;
        Tri<n> t(m);
        int c=root15(m);
        V f={3*c,-3*c,3*c,-3*c};
        for(auto const &r:T)for(int b=0;b<8;b++){
            V u=trn(r,b);
            L row[4]={};
            for(int i=j;i>=0;i--){
                int scale=1<<max(0,i-1);
                int a0=i==j?0:6*(i+1);
                for(int z=0;z<4;z++){
                    V w=trn(u,2*z);
                    V p=d==6?mul(w,f,m):w;
                    for(int h=0;h<4;h++)for(int l=0;l<3;l++){
                        int v=four[z][l]*scale;
                        row[h][a0+(2*l+5)%6]+=2*v*w[h];
                        row[h][a0+2*l]+=(i==1?2:1)*v*p[h+4];
                    }
                }
                if(i)u=trn(mul(u,u,m),neg(fo));
            }
            for(auto&r:row)t.put(r);
        }
        for(int i=0;i<4;i++)for(int b:{0,1}){
            L r{};
            for(int k=0;k<3;k++)
                r[(2*k+(b?0:5))%6]=four[i][k]*(m/(b&&j>1?16:8));
            t.put(r);
        }
        a=t.rows;
    }
    struct System{
        int z[n],w[5];
        bool ok;
        System(const Columns&c,int q,int l,const F&X,const F&Y={},const F&M={}){
            int m=c.m;
            z[5]=(l==0?q:0);ok=true;
            for(int i=0;i<j;i++){
                auto &p=i==0?X:i==1?Y:M;
                int s=(i>0 && (l&(1<<(i-1))))?1:-1;
                for(int k=0;k<5;k++)z[6*(i+1)+k]=s*p[k];
                z[6*(i+1)+5]=i<2?s*q:0;
            }
            for(int i=0;i<n;i++){
                int u=0;
                for(int k=max(5,i);k<n;k++)u+=c.a[i][k]*z[k];
                if(i<5)w[i]=rem(-u,m);
                else if(rem(u,m)){ok=false;return;}
            }
        }
        template<class Emit>bool dfs(const Columns&c,int i,F&v,F const&lo,F const&hi,Emit emit)const{
            if(!ok)return false;
            int b=w[i],p=c.a[i][i],m=c.m;
            for(int t=i+1;t<5;t++)b-=c.a[i][t]*v[t];
            if(rem(b,p))return false;
            for(int h=lo[i]+rem(b/p-lo[i],m/p);h<=hi[i];h+=m/p){
                v[i]=h;
                if(i?dfs(c,i-1,v,lo,hi,emit):emit())return true;
            }
            return false;
        }
    };
};

struct Pair {int a,b;};
Pair times(Pair u,Pair v,int m){
    return {rem(ll(u.a)*v.a+2LL*eps()*u.b*v.b,m),
            rem(ll(u.a)*v.b+ll(u.b)*v.a,m)};
}
Pair plusp(Pair u,Pair v){return {u.a+v.a,u.b+v.b};}
Pair entry(V const&c,int i){return {c[i/2],(i&1)?-c[4+i/2]:c[4+i/2]};}
V second(F y,int q){
    V v;
    for(int i=0;i<4;i++){
        int h=q,l=0;
        for(int k=0;k<3;k++){
            l+=four[i][k]*y[2*k];
            if(k)h+=four[i][k]*y[2*k-1];
        }
        assert(!(h%8||l%8));
        v[i]=h/4;v[i+4]=l/8;
    }
    return v;
}
using Beta=array<array<Pair,8>,8>;
Beta ratios(V c,int j,int q){
    Beta t;
    int m=4*q;
    for(int i=0;i<8;i++){
        Pair u=entry(c,i);
        int x=u.a*u.a-2*eps()*u.b*u.b;
        assert(bit(abs(x))==1<<j);
        int a=inv(x/(1<<j),m);
        for(int k=0;k<8;k++){
            Pair v=times(entry(c,plusg(i,k)),{u.a,-u.b},m<<j);
            assert(!((v.a|v.b)% (1<<j)));
            t[k][i]={rem((v.a>>j)*a,m),rem((v.b>>j)*a,m)};
        }
    }
    return t;
}
bool lowpar(Beta const&t,V c,V v,F x,int q){
    int m=4*q;
    for(auto const&h:t)for(int k=0;k<8;k++){
        Pair a[4]={};
        for(int i=0;i<8;i++){
            int l=plusg(k,i);
            Pair b=times(h[i],entry(v,l),m);
            Pair s=times(times(h[i],h[i],m),entry(c,l),m);
            a[i/2]=plusp(a[i/2],{b.a-s.a,b.b-s.b});
        }
        auto check=[&](Pair p){return !rem(p.a,m)&&!rem(p.b,m);};
        if(!check(plusp(plusp(a[0],a[1]),plusp(a[2],a[3]))))return false;
        if(x[1]==q)for(int i=0;i<3;i++)if(!check(plusp(a[i],a[i+1])))return false;
    }
    return true;
}
bool fourth(Beta const&t,V v,F y,int q){
    int m=4*q;
    for(auto const&h:t)for(int k=0;k<4;k++){
        int a[4]={};
        for(int i=0;i<8;i++){
            Pair b=times(times(h[i],h[i],m),entry(v,plusg(i,2*k)),m);
            a[i/2]+=b.a;
        }
        int j=(4-k)%4;
        a[j]-=2*q*h[2*j].a;
        auto check=[&](int x){return !rem(x,m);};
        if(!check(a[0]+a[1]+a[2]+a[3]))return false;
        if(y[1]==q)for(int i=0;i<3;i++)if(!check(a[i]+a[i+1]))return false;
        if(y[3]==q&&!check(a[0]+a[2]))return false;
        if(y[1]==q&&y[3]==q&&!check(a[0]))return false;
    }
    return true;
}

constexpr int D=256;
using Line=array<int,13>;
using Mat=array<Line,13>;
Mat gramrows(H const&T,int q){
    constexpr int m=1<<22;
    Tri<13> t(m);
    H b[6];
    for(int h=0;h<6;h++)for(int k=0;k<8;k++){
        V x{};
        for(int g=0;g<8;g++)x=x+((h==2||h==3?2:1)*Fourier[h][g])*trn(id[k],g);
        b[h][k]=gram(x);
    }
    V a[16],u[16];
    for(int i=0;i<8;i++){
        a[i]=2*T[i];u[i]={};
        a[8+i]=mul(T[i],T[i],m);
        u[8+i]=(-1)*trn(T[i],fo);
    }
    for(int i=0;i<16;i++){
        V c[6],r[6];
        for(int h=0;h<6;h++)for(int k=0;k<8;k++){
            c[h][k]=rem(dot(a[i],b[h][k]),m);
            r[h][k]=rem(dot(u[i],b[h][k]),m);
        }
        for(int k=0;k<16;k++)for(int l=0;l<8;l++){
            V v=trn(a[k],l),w=trn(u[k],l);
            Line z{};
            for(int h=0;h<6;h++){
                int C=rem(dot(c[h],v),m),B=rem(dot(r[h],w),m);
                int H=rem(dot(c[h],w)+dot(r[h],v),m);
                if(!h)z[12]=8*(C+B+H);
                else if(h%2)z[h+1]=C,z[h+2]=4*B;
                else {
                    int j=h/2-1;
                    z[j]=4*C+16*B;
                    z[j+8]=4*C+8*H;
                    z[j+10]=-8*B;
                }
            }
            t.put(z);
        }
    }
    for(int i=8;i<13;i++){
        Line z{};z[i]=(i<12?q:1)*128;t.put(z);
    }
    for(int i=0;i<8;i++){
        Line z{};z[i]=128*D;
        assert(!t.put(z));
    }
    return t.rows;
}

int radbound(int x){
    assert(x>=0);
    ll z=8LL*x*x;
    int y=0;
    for(int b=1<<10;b;b/=2)if(ll((y+b)*D)*((y+b)*D)<=z)y+=b;
    assert(ll((y+1)*D)*((y+1)*D)>z);
    return y;
}
int floorD(int a){return a>=0?a/D:-((-a+D-1)/D);}
int ceilD(int a){return -floorD(-a);}
struct Candidate {
    F x,y;
    V b;
    bool operator<(Candidate const&r)const{return tie(x,y,b)<tie(r.x,r.y,r.b);}
};
struct Sieve{
    static constexpr int n=15;
    const int use[n]={225,226,227,224,242,241,243,237,254,221,258,193,170,228,223};
    int e,j,q;
    V lower,upper,b;
    F x,y;
    Mat t;
    Line u;
    array<ll,n> base;
    ll cap[n][8];
    Columns<2> C4;
    Columns<3> C8;
    bool stable,forbid;
    int flags;
    map<Candidate,int>&out;
    ll pairs=0,full=0,last=0;
    Sieve(H const&L,int e,int j,map<Candidate,int>&z):
        e(e),j(j),q(1<<e),t(gramrows(L,q)),C4(L,q),C8(L,q),out(z){}
    ll offset(Cut const&c)const{
        return (tol+c[0])*D+(c[9]*x[1]+c[10]*x[3]+c[11]*y[1]+c[12]*y[3]+
                         c[13]*x[0]+c[14]*y[0])*(D/q);
    }
    void setup(){
        for(int i=0;i<n;i++){
            auto const&c=cuts.at(use[i]);base[i]=offset(c);
            for(int k=0;k<2;k++)cap[i][k]=upper[k]*c[k+1];
            for(int k=2;k<8;k+=2){
                cap[i][k]=lower[k]*c[k+1];
                cap[i][k+1]=lower[k+1]*c[k+2]+(D-lower[k]-lower[k+1])*max(c[k+1],c[k+2]);
            }
        }
    }
    bool early(int k)const{
        for(int i=0;i<n;i++){
            auto const&c=cuts[use[i]];
            ll z=base[i];
            for(int l=0;l<k;l++)z+=cap[i][l];
            for(int l=k;l<8;l++)z+=b[l]*c[l+1];
            if(z<0)return false;
        }
        return true;
    }
    bool final()const{
        for(auto const&c:cuts){
            ll z=offset(c);
            for(int k=0;k<8;k++)z+=b[k]*c[1+k];
            if(z<0)return false;
        }
        return true;
    }
    bool higher(Columns<2>::System const&j0,Columns<2>::System const&j1)const{
        F nl,nh,ml,mh,hl,hh,kl,kh,delta,N,M,U,V;
        for(int i=0;i<5;i++){
            if(i%2==0){
                int s=b[i+2]+b[i+3],r=b[i+2]-b[i+3],v=(D-s)*q;
                mh[i]=nh[i]=radbound(v);
                ml[i]=nl[i]=-mh[i];
                delta[i]=4*q*r;
                if(delta[i]%D)return false;
                delta[i]/=D;
                hl[i]=ceilD(2*(q*r-v));
                hh[i]=floorD(2*(q*r+v));
            }else{
                int v=2*q*b[i/2]-D*y[i];
                nl[i]=ceilD(2*v-q*D);nh[i]=floorD(v);
                mh[i]=hh[i]=floorD(q*D-v);ml[i]=hl[i]=-mh[i];
            }
        }
        if(!j0.dfs(C4,4,N,nl,nh,[]{return true;}))return false;
        return j1.dfs(C4,4,M,ml,mh,[&](){
            Columns<3>::System j2(C8,q,1,x,y,M),j3(C8,q,3,x,y,M);
            if(!j3.ok)return false;
            return j2.dfs(C8,4,U,hl,hh,[&](){
                for(int i=0;i<5;i++){
                    if(i%2==0)kl[i]=kh[i]=eps()*(U[i]-delta[i]);
                    else {kh[i]=hh[i]-abs(U[i]);kl[i]=-kh[i];}
                }
                return j3.dfs(C8,4,V,kl,kh,[]{return true;});
            });
        });
    }
    void save(){
        full++;
        if(!stable){
            bool exact=true;
            for(int i=0;i<2;i++)if(2*b[i]*q!=D*(q+y[2*i+1]))exact=false;
            for(int i=2;i<8;i+=2)if(b[i]+b[i+1]!=D)exact=false;
            if(exact)return;
        }
        if(d==2&&j&&y[1]==q&&y[3]==q){
            if(e>=5&&forbid)return;
            if(e==4&&forbid&&(!b[3]||!b[7]))return;
            if(e==6&&(!b[3]||!b[7]))return;
        }
        last++;
        F r=x,v=y;
        for(int&i:r)i*=D/q;
        for(int&i:v)i*=D/q;
        out[{r,v,b}]|=flags;
    }
    void visit(int k,Columns<2>::System const&j0,Columns<2>::System const&j1){
        int hi=upper[k],lo=lower[k];
        if(k>=2&&!(k%2))hi=min(hi,D-b[k+1]);
        if(hi<lo)return;
        ll a=-u[k];
        for(int i=k+1;i<8;i++)a-=ll(t[k][i])*b[i];
        int m=128*D,p=t[k][k];
        assert(p<=m);
        int f=rem(a,m);
        if(f%p)return;
        for(int z=hi-rem(hi-f/p,m/p);z>=lo;z-=m/p){
            b[k]=z;
            if((k<2||k%2==0)&&!early(k)){
                if(k<2)break;
                continue;
            }
            if(k)visit(k-1,j0,j1);
            else if(higher(j0,j1)){
                if(!final())break;
                save();
            }
        }
    }
    void masses(){
        int l=D/q;
        Line z={0,0,0,0,0,0,0,0,l*x[1],l*x[3],l*y[1],l*y[3],D};
        for(int k=0;k<13;k++){
            ll a=0;
            for(int i=8;i<13;i++)a+=ll(t[k][i])*z[i];
            u[k]=rem(a,128*D);
            if(k>=8&&u[k])return;
        }
        for(int i=0;i<2;i++){
            int a=x[2*i+1],b=y[2*i+1];
            lower[i]=max({a,-2*a,b})*l;upper[i]=(q+b)*l/2;
        }
        for(int i=2;i<8;i+=2){
            lower[i]=abs(x[i-2])*l;
            lower[i+1]=abs(y[i-2])*l;
            upper[i]=D-lower[i+1];upper[i+1]=D-lower[i];
        }
        Columns<2>::System j0(C4,q,0,x,y),j1(C4,q,1,x,y);
        if(!j0.ok||!j1.ok)return;
        setup();
        visit(7,j0,j1);
    }
    void run(H const&L,map<V,int> const&rows){
        Columns<1> c(L,q);
        for(auto const&[z,f]:rows){
            flags=f;
            forbid=true;
            for(int i=0;i<4;i++)if(z[i]%4)forbid=false;
            x=eigen(z);
            F lo,hi;
            for(int i=0;i<5;i++){
                lo[i]=i%2?2*max(x[i],-2*x[i])-q:abs(x[i])-q;
                hi[i]=i%2?q:-lo[i];
            }
            Beta a=ratios(z,j,q);
            Columns<1>::System(c,q,0,x).dfs(c,4,y,lo,hi,[&](){
                if(!coarse(x,&y,q))return false;
                V v=second(y,q);
                if(!lowpar(a,z,v,x,q))return false;
                pairs++;
                stable=d!=2||fourth(a,v,y,q);
                masses();
                return false;
            });
        }
    }
};

int main(){
    for(int d0:{2,6}){
        Input p;p.read(d0);
        for(int j:{0,1}){
            auto w=weights(p,j);
            for(int e=1+j;e<7;e++){
                if(w[e].empty())continue;
                int q=1<<e;
                auto a=initial(j,q);
                Extend t;
                auto o=t.build(w[e],a,j,e);
                map<Candidate,int> z;
                ll pairs=0,full=0,last=0;
                for(auto const&[h,u]:o){
                    Sieve r(h,e,j,z);r.run(h,u);
                    pairs+=r.pairs;full+=r.full;last+=r.last;
                }
                cout<<"* "<<d<<" "<<j<<" "<<e<<" "<<w[e].size()<<" "<<o.size()
                    <<" "<<pairs<<" "<<full<<" "<<last<<" "<<z.size()<<'\n';
                for(auto const&[c,f]:z){
                    cout<<d<<" "<<f;
                    for(int x:c.x)cout<<" "<<x;
                    for(int x:c.y)cout<<" "<<x;
                    for(int x:c.b)cout<<" "<<x;
                    cout<<'\n';
                }
                cout.flush();
            }
        }
    }
}
