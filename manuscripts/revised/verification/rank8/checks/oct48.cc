// Conductor 48. Local orders and rotations of orders 2, 4, 8, 16.
// Compile with g++ -std=c++17 -O2 oct48.cc. Integer arithmetic only.
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using ll = int64_t;
template<int n> using Vec = array<int,n>;
using F = Vec<8>;
using Basis = array<F,8>;
constexpr int mod = 1<<18;
int rem(ll x, int m=mod) { return int(x & (m-1)); }
int invodd(int x) {
    assert(x&1);
    int a = 1;
    for (int i=0; i<5; ++i) a=rem(ll(a)*(2-ll(a)*x));
    return a;
}

// The power basis in r=x-1. P(r+1)=r^8+8r^7+...+8r-2.
F mon(int i, int n=1) { F a{}; a[i]=n; return a; }
const F one=mon(0), r=mon(1);
F operator+(F a, const F& b) {
    for (int j=0;j<8;j++) a[j]=rem(a[j]+b[j]);
    return a;
}
F operator-(F a, const F& b) {
    for (int j=0;j<8;j++) a[j]=rem(a[j]-b[j]);
    return a;
}
F operator*(int n, F a) {
    for (int& x:a) x=rem(ll(x)*n);
    return a;
}
F operator*(const F& a,const F& b) {
    ll v[15]={};
    for (int i=0;i<8;i++) if (a[i])
        for (int j=0;j<8;j++) v[i+j]+=ll(a[i])*b[j];
    constexpr F f={2,-8,-12,24,30,-8,-20,-8};
    for (int i=14;i>=8;--i) {
        int t=rem(v[i]);
        for (int j=0;j<8;j++) v[i-8+j]+=ll(t)*f[j];
    }
    F w{};
    for(int i=0;i<8;i++) w[i]=rem(v[i]);
    return w;
}
F powr(F a,int n) {
    F w=one;
    for (;n;n/=2,a=a*a) if(n&1) w=w*a;
    return w;
}
F inverse(F a) {
    assert(a[0]&1);
    F b=one;
    for (int j=0;j<8;j++) b=b*(2*one-a*b);
    assert(b*a==one);
    return b;
}
F normed(F a) { return invodd(a[0])*a; }
F expand(const F& a,const Basis& B) {
    F w{};
    for(int j=0;j<8;j++) w=w+a[j]*B[j];
    return w;
}
int dot(const F& a,const F& b) {
    ll w=0;
    for(int j=0;j<8;j++) w+=ll(a[j])*b[j];
    return rem(w);
}
Basis G[8];
F tr, ratio[8], ep[4];
int trc(const F& a) { return dot(a,tr); }
vector<F> bits[4];
void setup() {
    F x=one+r, c[48];
    c[0]=2*one; c[1]=x;
    for (int j=2;j<48;j++) c[j]=x*c[j-1]-c[j-2];
    const F ex={1,31,37,43,25,7,13,19};
    for(int g=0;g<8;g++) {
        F a=c[ex[g]]-one;
        for(int j=0;j<8;j++) G[g][j]=powr(a,j);
        ratio[g]=a*F{8,12,-24,-30,8,20,8,1};
        for(int& z:ratio[g]) {assert(!(z&1)); z/=2;}
        assert(rem((r*ratio[g])[0]-a[0],mod/2)==0);
    }
    for(int i=0;i<8;i++) {
        F v{};
        for(auto& h:G) v=v+h[i];
        tr[i]=v[0]; assert(v==tr[i]*one && tr[i]%8==0);
    }
    Basis t;
    for(int j=0;j<8;j++) t[j]=powr(x,j);
    ep[1]=expand(F{-4,-9,82,75,-52,-46,8,7},t);
    ep[2]=expand(F{-1,0,21,0,-13,0,2,0},t);
    ep[3]=ep[1]*ep[2];
    // Squares of all local units modulo four are fixed by the input
    // modulo two. Above four lift all unit residues, up to odd scalars.
    set<F> squares;
    for(int mask=1;mask<256;mask+=2) {
        F a{};
        for(int j=0;j<8;j++) a[j]=(mask>>j)&1;
        F u=normed(a*a);
        for(int& z:u) z=rem(z,4);
        squares.insert(u);
    }
    bits[1].assign(squares.begin(),squares.end());
    for(int j=1;j<8;j++) {
        bits[2].push_back(one+4*mon(j));
        bits[3].push_back(one+8*mon(j));
    }
}

// Row reduction over Z_2 modulo 2^l. Certificate rows may follow the pivots.
template<size_t n> using Rows=vector<array<int,n>>;
template<size_t n> void echelon(Rows<n>& a,int pivots,int m) {
    for(auto& row:a) for(int& x:row) x=rem(x,m);
    for(int j=0;j<pivots;j++) {
        int l=-1,d=m;
        for(int i=j;i<int(a.size());i++) {
            int x=a[i][j];
            if(x && (x&-x)<d) {l=i;d=x&-x;}
        }
        assert(l>=0);
        swap(a[l],a[j]); int inv=invodd(a[j][j]/d);
        for(size_t k=j;k<n;k++) a[j][k]=rem(ll(a[j][k])*inv,m);
        for(int i=0;i<int(a.size());i++) if(i!=j) {
            int q=a[i][j]/d;
            if(q) for(size_t k=j;k<n;k++) a[i][k]=rem(a[i][k]-ll(q)*a[j][k],m);
        }
    }
}
Basis hnf(vector<F> a) {
    echelon(a,8,32);
    Basis B; copy_n(a.begin(),8,B.begin());
    return B;
}
int index2(const Basis& H) {
    int n=0;
    for(int i=0;i<8;i++) for(int x=H[i][i];x>1;x/=2) n++;
    return n;
}
bool contains(const Basis& H,F v) {
    for(int j=0;j<8;j++) {
        if(v[j]%H[j][j]) return false;
        v=v-(v[j]/H[j][j])*H[j];
    }
    return true;
}
Basis generated(const Basis& U,int h) {
    vector<F> a(U.begin(),U.end());
    for(int i=0;i<8;i++) a.push_back(mon(i,1<<((2*h+7-i)/8)));
    Basis B=hnf(a);
    while(true) {
        a.assign(B.begin(),B.end());
        for(int i=1;i<8;i++) for(int j=i;j<8;j++) a.push_back(B[i]*B[j]);
        Basis H=hnf(a);
        if(H==B) return H;
        B=H;
    }
}
set<Basis> orders;
void enlarge(Basis B,const vector<F>& traces,int h,int den) {
    // All index-two steps in O. The trace of the final order is the only
    // condition depending on the particular lift in this group.
    set<Basis> layer{B};
    for(int level=index2(B);level>h;level--) {
        set<Basis> next;
        for(const Basis& H:layer) for(int mask=2;mask<256;mask+=2) {
            F v{};
            for(int i=1;i<8;i++) if(mask>>i&1) v=v+H[i];
            if(any_of(v.begin(),v.end(),[](int x){return x&1;})) continue;
            for(int& x:v) x/=2;
            if(!contains(H,v*v)) continue;
            bool ok=true;
            for(int j=1;j<8&&ok;j++) ok=contains(H,v*H[j]);
            if(!ok) continue;
            vector<F> a(H.begin(),H.end()); a.push_back(v);
            Basis E=hnf(a);
            if(next.count(E)) continue;
            for(auto& f:traces) {
                ok=true;
                for(int j=1;j<8&&ok;j++) ok=rem(dot(E[j],f),den)==0;
                if(ok) {next.insert(E);break;}
            }
        }
        layer.swap(next);
    }
    orders.insert(layer.begin(),layer.end());
}
void search(int j,int type) {
    vector<F> next{one};
    F rat[8]; for(int g=0;g<8;g++) rat[g]=powr(ratio[g],j);
    for(int n=0;n<=4;n++) {
        if(n==1 || n==2) next=bits[1];
        if(n>=3) for(F t:bits[n-1]) {
            int d=int(next.size());
            for(int i=0;i<d;i++) next.push_back(next[i]*t);
        }
        int den=8<<n,h=4*n-j/2;
        vector<F> live;
        map<Basis,Basis> cache;
        map<Basis,vector<F>> perms;
        for(auto z:next) {
            z=z*ep[type];
            F q=z*mon(j);
            if(rem(trc(q),den)) continue;
            Basis u,a;
            F iz=inverse(z);
            bool ok=true,obstruction=false;
            for(int g=0;g<8;g++) {
                u[g]=expand(z,G[g])*iz*rat[g];
                a[g]=q*u[g];
                for(int t=0;t<g+1;t++) {
                    F w=a[g]*u[t];
                    int value=trc(w);
                    if(rem(value,den)) {ok=false;break;}
                    if(n==4 && rem(value-trc(q),2*den)) {
                        const F iv={0,1,6,7,4,5,2,3};
                        F b=expand(w,G[iv[g]])+expand(w,G[iv[t]])-w-q;
                        if(all_of(b.begin(),b.end(),[](int x){return !(x&1);}))
                            obstruction=true;
                    }
                }
                if(!ok) break;
            }
            if(!ok) continue;
            if(n==4) assert(obstruction);
            else if(n>=2) live.push_back(z*inverse(ep[type]));
            if(h<0) continue;
            for(F& f:u) for(int& x:f) x=rem(x,16);
            auto it=cache.find(u);
            if(it==cache.end()) it=cache.emplace(u,generated(u,h)).first;
            auto& H=it->second;
            if(index2(H)<h) continue;
            F f;
            for(int i=0;i<8;i++) f[i]=rem(trc(q*mon(i)),den);
            for(auto& e:H) if(rem(dot(e,f),den)) ok=false;
            if(ok) perms[H].push_back(f);
        }
        next.swap(live);
        for(auto& [H,T]:perms) enlarge(H,T,h,den);
    }
}

// The five modes are 12,8,24,16,48. Real coordinates, then two complex pairs.
constexpr int d2[]={4,8,8,16,16}, d[]={12,8,24,16,48};
constexpr int beginat[]={0,1,2,3,5}, last[]={0,1,2,4,6};
constexpr int scale=16, Q=4*scale;
using Mode=Vec<7>;
using Shape=Vec<6>;
Basis J,K;
F signflip(F a) {
    F w=a;
    for(int j=1;j<8;j++) w[j]=rem(-a[8-j]);
    return w;
}
F shift(F a,int i) {
    F w;
    for(int j=0;j<8;j++) w[(i+j)%8]=(i+j<8?a[j]:rem(-a[j]));
    return w;
}
void setuptrace() {
    // r= -1-z^5-u(z^3+z^5), z=zeta_16, u=zeta_3.
    F a=one,b{};
    for(int i=0;i<8;i++) {
        J[i]=signflip(a); K[i]=signflip(b);
        F t=shift(b-a,3)+shift(b-a,5);
        a=shift(b,3)+shift(b,5)-a-shift(a,5); b=t-b-shift(b,5);
    }
}
F coeff(Mode x,int constant=0,int multiplier=1) {
    return Q*constant*one+multiplier*F{0,x[3]+x[5],x[1]+x[2],x[4]+x[6],
                       2*x[0],x[6]-x[4],x[2]-x[1],x[5]-x[3]};
}

// Gram test for the four level masses of the primitive dyadic types.
void quarters(const Basis& H) {
    const int M=1<<15;
    constexpr int chars[5][8]={{1,-1,1,-1,1,-1,1,-1},
        {1,1,-1,-1,1,1,-1,-1},{1,-1,-1,1,1,-1,-1,1},
        {2,2,0,0,-2,-2,0,0},{2,-2,0,0,-2,2,0,0}};
    auto proj=[&](F a,F b,int i) {
        int n=0;
        for(int g=0;g<8;g++) n+=chars[i][g]*(trc(expand(a,G[g])*b)/8);
        return rem(n,M);
    };
    Rows<10> L;
    for(F a:H) for(F b:H) {
        Vec<10> s{},r0{},v{},t{};
        for(int i=0;i<5;i++) {
            int u=proj(a,b,i);
            s[i]=64*u/d2[i]; r0[i]=32*proj(a,expand(b*b,G[1]),i)/d2[i];
            v[5+i]=128*u/d2[i];
            t[i]=16*proj(a*a,b*b,i)/d2[i]; t[5+i]=s[i];
        }
        L.insert(L.end(),{s,r0,v,t});
    }
    echelon(L,10,M);
    for(int j=0;j<10;j++) {
        Vec<10> b{}; b[j]=(j==3||j==4||j==8||j==9)?256:M/2;
        for(int i=0;i<10;i++) {
            assert(b[i]%L[i][i]==0);
            int c=b[i]/L[i][i];
            for(int t=i;t<10;t++) b[t]=rem(b[t]-ll(c)*L[i][t],M);
        }
    }
}

int isq(ll t) {
    int a=0;
    for(int h=1<<28;h;h/=2) if(ll(a+h)*(a+h)<=t) a+=h;
    return a;
}
int norm2(const Mode& a,int i) {
    int t=0; for(int j=beginat[i];j<=last[i];j++) t+=a[j]*a[j];
    return t;
}
struct Box {
    Mode lo{},hi{};
    int sq[5]{};
    void side(int i,int a,int b) {lo[i]=a;hi[i]=b;}
    void radius(int i,int s) {
        assert(s>=0);
        sq[i]=s;
        for(int j=beginat[i];j<=last[i];j++) side(j,-isq(s),isq(s));
    }
    void fix(int i,int v) {side(i,v,v);}
};
Box unit;
struct Trace {
    // T[q] evaluates the two Q(zeta_3) coordinates at the 2^q powers
    // of the basis rows, conjugating the result at odd q.
    F T[5][16];
    Rows<23> L;
    int change[16]{},tr0=0;
    Trace(const Basis& H) {
        for(int j=0;j<8;j++) {
            F a=H[j];
            for(int q=0;q<5;q++,a=a*a) {
                F f=expand(a,J),g=expand(a,K);
                T[q][j]=(q%2?f-g:f);
                T[q][j+8]=(q%2?F{}-g:g);
            }
        }
        for(int i=0;i<16;i++) {
            Vec<23> row{}; row[7+i]=1;
            for(int j=0;j<7;j++) {
                Mode x{}; x[j]=1;
                row[j]=dot(T[0][i],coeff(x));
            }
            L.push_back(row); tr0|=(T[0][i][0]&1)<<i;
        }
        echelon(L,7,1<<14);
        for(int i=0;i<16;i++) for(int j=0;j<16;j++)
            change[i]|=(L[i][7+j]&1)<<j;
    }
    // Odd coefficients of the dyadic rotations, and the constant at 4.
    // v[0],v[1] encode S,V. v[2] is the i coefficient at 4 unless j=2.
    // v[3] is the coefficient numbered k mod 4 at 8.
    int parity(int j,int k,array<F,4> v) const {
        int code=0, n=1<<(j-1);
        for(int i=0;i<16;i++) {
            int a=dot(T[j][i],v[0]);
            for(int t=1;t<j;t++) {
                int m=1<<(t-1);
                a+=(k&m?-m:m)*dot(T[j-t][i],v[t]);
            }
            if(rem(a,n*Q)) return -1;
            code|=((a/(n*Q))&1)<<i;
        }
        return code;
    }
    template<class Action>
    void enumerate(int code,const Box& box,Action emit,int step=2*Q) const {
        if(code<0) return;
        int target[7];
        for(int j=15;j>=0;--j) {
            int x=change[j]&code;
            x^=x>>8; x^=x>>4; x^=x>>2; x^=x>>1;
            if(j>=7) {if(x&1) return;}
            else target[j]=(x&1)*(step/2);
        }
        Mode a{};
        auto visit=[&](auto self,int j)->void{
            if(j<0) {emit(a);return;}
            int t=target[j];
            for(int i=j+1;i<7;i++) t-=a[i]*L[j][i];
            int h=L[j][j]; assert(h<=step);
            if(rem(t,h)) return;
            int l=box.lo[j]+rem(t/h-box.lo[j],step/h);
            for(a[j]=l;a[j]<=box.hi[j];a[j]+=step/h) {
                if(j==3 && norm2(a,3)>box.sq[3]) continue;
                if(j==5 && norm2(a,4)>box.sq[4]) continue;
                self(self,j-1);
            }
        };
        visit(visit,6);
    }
};

// Upper bounds in millionths. The two integers truncate cos(pi/8),sin(pi/8).
constexpr int R=1000000, co=923879, si=382683;
int roots[5],contrib[2][33*33][33*33];
int slot(const Mode& a,int i) {
    int j=beginat[i];
    return (a[j]+scale)*33+a[j+1]+scale;
}
bool fits(int n,int v) {
    int u=scale*scale-n-v;
    return u>=0 && u*u>=4*n*v;
}
int up(ll a,ll b) {assert(a>=0); return int((a+b-1)/b);}
void bounds() {
    for(int i=0;i<5;i++) {
        roots[i]=isq(ll(R)*R*d[i]);
        unit.radius(i,scale*scale);
    }
    for(int i=3;i<5;i++) for(int j=0;j<1089;j++) for(int k=0;k<1089;k++) {
        int& val=contrib[i-3][j][k];
        val=-1;
        int a=j/33-scale,b=j%33-scale,c=k/33-scale,e=k%33-scale;
        if(!fits(a*a+b*b,c*c+e*e)) continue;
        auto loss=[i](int u,int v) {
            return max(0,abs(i==3?co*v-si*u:co*u-si*v)/scale-2);
        };
        int t=loss(a,b)+loss(c,e);
        int f=isq(ll(R)*R-ll(t)*t)+1;
        if(i==3) {
            int z=2*f+5-(co*(a+c)+si*(b+e))/scale;
            val=up(2LL*R*z,3*roots[i]);
        } else val=up(2LL*R*f,roots[i]);
    }
}
int excess(Mode x,Mode y) {
    for(int i=0;i<3;i++) if(abs(x[i])+abs(y[i])>scale) return -1;
    int a=contrib[0][slot(x,3)][slot(y,3)], b=contrib[1][slot(x,4)][slot(y,4)];
    if(a<0||b<0) return -1;
    return a+b+up(ll(R)*R,roots[0])+up(ll(R)*R,roots[2])
        +up(ll(R)*R*(2*scale-x[1]-y[1]),3*scale*roots[1])-3*R/2+1;
}
Box fourth(Mode x,Mode y,int gap) {
    Box b;
    for(int i=0;i<5;i++) {
        auto lower=[i](Mode z){return isq(ll(R)*R*norm2(z,i)/(scale*scale));};
        ll room=ll(R)-lower(x)-lower(y);
        int a=(i%2?3:1), c=(i%2?2:1)*(i>=3?2:1);
        ll s1=room*room*scale*scale*d2[i]/(ll(R)*R);
        ll s2=ll(gap)*gap*scale*scale*d2[i]*d[i]*a*a/(ll(R)*R*c*c);
        b.radius(i,int(min(s1,s2)));
    }
    return b;
}

// Four odd coefficients at order 16. The only unprescribed coordinates
// belong to the two real modes of ternary conductor.
bool sixteen(const Trace& T,F b,F w,F m,F l,F n,int u,int v) {
    constexpr int a[4][4]={{1,0,1,0},{0,1,0,1},{0,-1,0,1},{-1,0,1,0}};
    for(int k:{1,3,5,7}) {
        Box box;
        box.side(0,-10,10); box.side(2,-14,14);
        for(int j=3;j<=6;j++) box.fix(j,a[k/2][j-3]*(j<5?u:v)*scale);
        box.sq[3]=box.sq[4]=4*scale*scale;
        int code=T.parity(4,k,{b,w,m,(k&2)?n:l});
        bool ok=false;
        T.enumerate(code,box,[&](Mode){ok=true;});
        if(!ok) return false;
    }
    return true;
}
ll terminal=0,fixed_y=0,primitive=0;
bool primitive_order(const Basis& H) {
    // Elements supporting the four-coordinate argument.
    F x=r+one;
    F r3=powr(x,4)-4*powr(x,2)+2*one;
    F r2=powr(x,6)-6*powr(x,4)+9*powr(x,2)-2*one;
    F t{};
    for(int i=0;i<4;i++) {
        F y=expand(x,G[i]);
        t=t+y;
        if(!contains(H,4*y)) return false;
    }
    return contains(H,4*r2) && contains(H,4*r3)
           && contains(H,8*r2*r3) && contains(H,4*r2*r3+2*t);
}
void follow(const Trace& T,Mode x,Mode y,const Box& fourth_box,bool prim) {
    // u (resp. v) is twice the S-minus-V level mass difference at 16 (resp. 48).
    F b=coeff(x,1),w=coeff(y,1,2);
    Box box=fourth_box;
    box.side(0,4*abs(x[0])-2*scale,2*scale-4*abs(y[0]));
    box.radius(3,0); box.radius(4,0);
    bool close=x[1]+y[1]==-scale/2;
    int L[3]={765,800,670};
    for(int j=0;j<3;j++)
        L[j]=max(close?968:L[j],1000*(abs(x[j])+abs(y[j]))/scale);
    T.enumerate(T.parity(2,1,{b,w}),box,[&](Mode M) {
        F m=coeff(M);
        Box z;
        int a=2*scale*(1000-L[0])/1000;
        z.side(0,-a,a);
        for(int j=1;j<=2;j++) z.side(j,4*abs(x[j])-2*scale,2*scale-4*abs(y[j]));
        T.enumerate(T.parity(3,1,{b,w,m}),z,[&](Mode A) {
            Box t=z; t.side(1,-z.hi[1],-z.lo[1]);
            T.enumerate(T.parity(3,3,{b,w,m}),t,[&](Mode C) {
                if(1000*abs(A[0])+1000*abs(C[0])>2*scale*(1000-L[0])) return;
                if(1000*abs(A[1]+C[1])>4*scale*(1000-L[1])) return;
                if(1000*abs(A[2]-C[2])>4*scale*(1000-L[2])) return;
                for(int u:{1,2}) for(int v=-2;v<=2;v++) {
                    if(16*norm2(x,4)>(2+v)*(2+v)*scale*scale) continue;
                    if(16*norm2(y,4)>(2-v)*(2-v)*scale*scale) continue;
                    if(!sixteen(T,b,w,m,coeff(A),coeff(C),u,v)) continue;
                    if(u==2 && v==2) {fixed_y++;continue;}
                    // Upper masses for S and the complementary bounds for V,
                    // in units of 1/(8*scale).
                    constexpr int D=8*scale;
                    int j=D/2+2*M[0], k=D/2+A[1]-C[1], l=D/2+A[2]+C[2];
                    int q16=(2+u)*D/4,n=(2+v)*D/4;
                    auto part=[](int i,int mass,int mult=1,int den=1) {
                        return up(ll(mult)*mass*R*R,ll(den)*D*roots[i]);
                    };
                    // X16=exp(-i*pi/8)*(-1-i)/2, Y16=0.
                    ll am=ll(q16)*R/D, b0=(co-si)/2-1;
                    int p16=up(2LL*(isq(am*am-b0*b0)+1)+(co+si)/2+2,6);
                    int p=p16+part(0,j)+part(2,l)+part(4,n,2)
                          +part(1,2*k-8*x[1],1,3);
                    int ycap=part(0,D-j,2)+part(2,D-l,2)+part(4,D-n,4)
                            +part(1,2*(D-k)-8*y[1],2,3)+part(3,D-q16,8,3);
                    if(min(p,ycap)<R-1) continue;
                    if(u==1 && v==1 && prim) {primitive++;continue;}
                    assert(x[1]==-scale/2 && y[1]==-scale/2);
                    assert(j==D && k==D/2 && l==5*D/8 && q16==D && n==0);
                    terminal++;
                }
            });
        });
    });
}
map<Shape,ll> shapes;
ll stage1=0;
void local(const Basis& H) {
    Trace T(H);
    bool checked=false;
    map<int,vector<Mode>> V;
    T.enumerate(0,unit,[&](Mode x) {
        F b=coeff(x,1);
        int c=T.parity(1,0,{b}); if(c<0) return;
        auto [it,add]=V.try_emplace(c);
        if(add) T.enumerate(c^T.tr0,unit,[&](Mode y){it->second.push_back(y);},Q);
        for(Mode y:it->second) {
            int gap=excess(x,y); if(gap<0) continue;
            stage1++;
            F w=coeff(y,1,2);
            Box box=fourth(x,y,gap), m=box;
            m.side(0,4*abs(x[0])-2*scale,2*scale-4*abs(y[0]));
            Vec<5> u,v; u.fill(100000); v.fill(100000);
            int c0=T.parity(2,0,{b,w});
            if(c0<0) continue;
            T.enumerate(c0^T.tr0,box,[&](Mode a) {
                for(int i=0;i<5;i++) u[i]=min(u[i],norm2(a,i));
            });
            if(u[0]==100000) continue;
            T.enumerate(T.parity(2,1,{b,w}),m,[&](Mode a) {
                for(int i=0;i<5;i++) v[i]=min(v[i],norm2(a,i));
            });
            bool ok=v[0]<100000;
            for(int i=1;i<5;i++) if(u[i]+v[i]>box.sq[i]) ok=false;
            if(!ok) continue;
            Shape s={x[1],y[1],x[3],x[4],y[3],y[4]};
            for(int& z:s) {assert((4*z)%scale==0);z=4*z/scale;}
            shapes[s]++;
            if(s[2]==-2 && s[3]==-2 && !s[4] && !s[5] && s[0]!=-4) {
                if(!checked) {quarters(H);checked=true;}
                follow(T,x,y,box,primitive_order(H));
            }
        }
    },Q);
}
int main() {
    setup(); setuptrace(); bounds();
    for(int t:{1,2,3}) for(int j:{0,2,4,6}) search(j,t);
    for(const Basis& H:orders) local(H);
    cout<<orders.size()<<" "<<stage1<<" "<<fixed_y<<" "<<primitive<<" "<<terminal<<"\n";
    for(auto [s,n]:shapes) {
        for(int x:s) cout<<x<<" ";
        cout<<n<<"\n";
    }
}
