// Independent verifier of the large quartic real estimate, rank seven.
// Compile with a C++17 compiler supporting __int128.  No external headers.
// All rejection tests use outward enclosures. Integer range failures abort.
// Compared with checks/orthogonal.py the computation uses Schur minors,
// a radial Fourier bound, a different grid and larger perturbation margins.
#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <cstdint>
#include <cmath>
using namespace std;

using Wide=__int128_t;
using Z=int64_t;
constexpr Z scale=1000000000000LL;
void require(bool ok){ if(!ok) throw runtime_error("certification failure"); }
Z cast(Wide t){
    require(-Wide(9000000000000000000LL)<t && t<Wide(9000000000000000000LL));
    return Z(t);
}
Z down(Wide a,Z b=scale){require(b>0);return cast(a>=0?a/b:-((-a+b-1)/b));}
Z up(Wide a,Z b=scale){return -down(-a,b);}
struct Q {
    Z lo,hi;
    Q(int i=0):lo(cast(Wide(i)*scale)),hi(lo){ }
    Q(Z a,Z b):lo(a),hi(b){require(a<=b);}
};
Q frac(int a,int b){return {down(Wide(a)*scale,b),up(Wide(a)*scale,b)};}
Q err(Z e){return {-e,e};}
Q operator+(Q a,Q b){return {cast(Wide(a.lo)+b.lo),cast(Wide(a.hi)+b.hi)};}
Q operator-(Q a){return {-a.hi,-a.lo};}
Q operator-(Q a,Q b){return a+-b;}
Q operator*(Q a,Q b){
    Wide t[4]={Wide(a.lo)*b.lo,Wide(a.lo)*b.hi,Wide(a.hi)*b.lo,Wide(a.hi)*b.hi};
    return {down(*min_element(t,t+4)),up(*max_element(t,t+4))};
}
Q operator*(int n,Q b){return n<0?Q(cast(Wide(n)*b.hi),cast(Wide(n)*b.lo)):Q(cast(Wide(n)*b.lo),cast(Wide(n)*b.hi));}
Q operator/(Q a,Q b){
    require(b.lo>0);
    return {down(Wide(a.lo)*scale,a.lo<0?b.lo:b.hi),up(Wide(a.hi)*scale,a.hi<0?b.hi:b.lo)};
}
Q operator/(Q a,int d){return {down(a.lo,d),up(a.hi,d)};}
Q sq(Q a){ Q p=a*a; return {max(Z(0),p.lo),p.hi}; }
Z rt(Z t){
    if(t<=0) return 0;
    Wide n=Wide(t)*scale;
    Z r=Z(sqrtl((long double)n)); // Initial guess only. Enclosure is integer verified.
    while(Wide(r)*r>n)--r;
    while(Wide(r+1)*(r+1)<=n)++r;
    require(r>=0 && Wide(r)*r<=n && n<Wide(r+1)*(r+1));
    return r;
}
Q root(Q a){require(a.hi>=0);return {rt(a.lo),rt(a.hi)+1};}
Q join(Q a,Q b){return {min(a.lo,b.lo),max(a.hi,b.hi)};}
bool cap(Q &a,Q b){
    if(max(a.lo,b.lo)>min(a.hi,b.hi))return false;
    a={max(a.lo,b.lo),min(a.hi,b.hi)};return true;
}

const Q s=frac(11,20),q=frac(3,10),rs5=root(frac(1,5));
const Q X(167*scale/1000,198*scale/1000),Y(-8*scale/1000,72*scale/1000);
const Q Zb(49*scale/1000,149*scale/1000),V(-37*scale/1000,37*scale/1000);
struct Row {Q p,y;};
const Row limits[3]={ {(s-X+Zb)/2,(q-Y+V)/2},{X,Y},{(s-X-Zb)/2,(q-Y-V)/2} };
bool reduce(Row &a,int i){return cap(a.p,limits[i].p)&&cap(a.y,limits[i].y);}
struct Cost{ Q l,j,H; };
vector<Cost> lines;
void costs(){
    // The smallest H >= 1 majorizing |l+i(j+1)| and |-l/3+i(1-j/3)|.
    // Choose complex multiplier for V with magnitude H/2 along (u,v).
    // A radial envelope gives a lower bound valid on the whole box.
    for(auto w:vector<pair<int,int>>{{12000,0},{18000,0},{13500,-6075},{180000,40000},{20000,0},{22500,10000},{100000,80000}}){
        Q l=frac(w.first,10000),j=frac(w.second,10000);
        Q H=join(1,join(root(sq(l)+sq(j+1)),root(sq(l)+sq(3-j))/3));
        lines.push_back({l,j,Q(H.hi,H.hi)});
    }
    // Some extra points at the intersection of the two bounding circles.
    for(int k=11;k<20;++k){
        Q H=frac(k,10),j=1-sq(H);
        lines.push_back({root((sq(H)-1)*(4-sq(H))),j,H});
    }
}
bool feasible(Q g,Row r,Row t,Row b){
    for(int k=0;k<3;k++)
    for(int l=0;l<3;l++)if(l!=k){
        Row a[3];a[k]=r;a[l]=t;a[3-k-l]=b;
        if(!reduce(a[0],0)||!reduce(a[1],1)||!reduce(a[2],2))continue;
        Row &A=a[0],&B=a[1],&C=a[2];
        if(!cap(A.p,s-B.p-C.p)||!cap(A.y,q-B.y-C.y)||
           !cap(C.p,s-A.p-B.p)||!cap(C.y,q-A.y-B.y)||
           !cap(B.p,s-A.p-C.p)||!cap(B.y,q-A.y-C.y)) continue;
        Q x=B.p,u=B.y,z=A.p-C.p,v=A.y-C.y;
        if(!cap(z,Zb)||!cap(v,V))continue;
        Q L=s-2*x,M=q-2*u;
        Z lambda=max({((11*L+2*M)/3-2*rs5).lo,(L+M-rs5).lo,(L-2*M-2*rs5).lo,(-(L+M)/3-rs5).lo});
        Q norm=root(sq(u)+sq(v)),rho=root(sq(x)+sq(z));
        // Homogeneous two-mode inequality, with an enlarged tolerance.
        if((2*rho+norm-rs5).lo>100000)continue;
        Z cap0=(Q(4)/g+frac(81,1000000)-s).hi-lambda;
        bool ok=true;
        for(auto price:lines){
            Q p=2*price.l*x+2*price.j*z+price.H*(norm-rs5);
            if(p.lo>cap0){ok=false;break;}
        }
        if(ok)return true;
    }
    return false;
}

// Each slot is e_i, except slot 7, which is the sum of the seven vectors.
// We use the identity  g*det(G[R,C]) = g*det(P[R,C]) - h_C^t adj(P[R,C]) h_R.
// For h in the indicated 3-plane this is a quadratic form. Store coefficients
// obtained by polarizing on the three unit vectors and their pairwise sums.
using V3=array<int,3>;
using V8=array<int,8>;
int shape;
V8 double_h(V3 U){
    auto [a,b,c]=U;
    V8 h=shape==0?V8{0,2*b+c,2*a+c,2*a,2*b,2*a+2*b,2*c,0}
                 :V8{0,2*b+c,2*a,2*a+2*b,2*b,2*a+2*b-c,2*c,0};
    for(int i=0;i<7;++i)h[7]+=h[i];
    return h;
}
int P40[8][8];
Z determinant(int n,Z a[4][4]){
    int p[4]={0,1,2,3};Z val=0;
    do{
        Z term=1;
        for(int k=0;k<n;++k){
            term=cast(Wide(term)*a[k][p[k]]);
            for(int i=0;i<k;++i)if(p[i]>p[k]) term=-term;
        }
        val=cast(Wide(val)+term);
    }while(next_permutation(p,p+n));return val;
}
struct Poly{
    // coefficients divided by c, times a^2,b^2,c^2,ab,ac,bc
    int coef[6],den;
    void setup(const vector<int>&R,const vector<int>&C){
        int n=R.size();
        auto eval=[&](V3 E)->Z{
            auto h=double_h(E);
            Z M[4][4]={};
            int h2=0;for(int i=0;i<7;++i)h2+=h[i]*h[i];
            for(int i=0;i<n;++i){
                for(int j=0;j<n;++j)M[i][j]=P40[R[i]][C[j]];
                M[i][n]=40*h[R[i]];
                M[n][i]=h[C[i]];
            }
            M[n][n]=h2;
            return determinant(n+1,M);
        };
        int k=0;
        for(int i=0;i<3;++i){V3 e{};e[i]=1;Z f=eval(e);require(abs(f)<1000000000);coef[k++]=f;}
        for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){
            V3 e{};e[i]=e[j]=1;Z f=eval(e)-coef[i]-coef[j];
            require(abs(f)<1000000000);coef[k++]=f;
        }
        den=4;for(int i=0;i<n;++i)den*=40;
    }
    Q operator()(const array<Q,3>&c) const{
        // Taylor enclosure about the midpoint; exact before final division.
        Wide t[3],u[3],D[3]={},value=0,error=0;
        for(int i=0;i<3;i++){
            t[i]=(c[i].lo+c[i].hi)/2;
            u[i]=c[i].hi-t[i];
        }
        constexpr int pairs[6][2]={{0,0},{1,1},{2,2},{0,1},{0,2},{1,2}};
        for(int k=0;k<6;k++){
            int i=pairs[k][0],j=pairs[k][1];
            value+=coef[k]*t[i]*t[j];
            D[i]+=coef[k]*t[j];D[j]+=coef[k]*t[i];
            error+=abs(coef[k])*u[i]*u[j];
        }
        for(int i=0;i<3;i++)error+=(D[i]<0?-D[i]:D[i])*u[i];
        return {down(value-error,den*scale),up(value+error,den*scale)};
    }
};
Poly dets[128],extendMinor[128][8][8];
void setup(){
    int A[7]={1,-1,-1,0,0,1,1},B[7]={1,-1,1,0,2,-1,0},e=shape==0?1:-1,C[7]={1,1,-e,2*e,0,-e,0};
    for(int i=0;i<8;++i)for(int j=0;j<8;++j)P40[i][j]=0;
    for(int i=0;i<7;++i)for(int j=0;j<7;++j){
        int w=40*(i==j)-8*A[i]*A[j]-5*B[i]*B[j]-5*C[i]*C[j];
        P40[i][j]=w;P40[i][7]+=w;P40[7][j]+=w;P40[7][7]+=w;
    }
    require(P40[0][0]==22 && P40[0][7]==12);
    for(int i=0;i<3;++i){
        V3 z{};z[i]=1;V8 w=double_h(z);
        for(int j=0;j<7;++j){
            int d=0;for(int k=0;k<7;++k)d+=P40[j][k]*w[k];
            require(d==40*w[j]);
        }
    }
    for(int m=0;m<128;m+=2)if(__builtin_popcount(m)<=2){
        vector<int> r;
        for(int i=1;i<7;++i)if(m&(1<<i))r.push_back(i);
        dets[m].setup(r,r);
        for(int a=0;a<8;++a)for(int b=0;b<8;++b){
            auto u=r,v=r;u.push_back(a);v.push_back(b);
            extendMinor[m][a][b].setup(u,v);
        }
    }
}
using Cell=array<Q,3>;
struct Data{
    Cell mon;
    Q g;
    Data(const Cell&c):mon(c),g(dets[0](mon)){}
    Q P(int m,int a,int b){return extendMinor[m][a][b](mon)/dets[m](mon);}
};
const Q bigerr=err(300000),smallerr=err(30000);  // 3e-7, 3e-8
bool pair_case(Data &d,int i,int j,int k){
    int m=(1<<i)+(1<<j);
    if(dets[m](d.mon).lo<scale/10000)return true;
    // det G_{ij} >= 1/(10000*13). A row small in i,j lies within
    // 2e-11 sqrt(2*130000) of the unit line, in projector norm.
    Row r={d.P(m,0,0)+bigerr,d.P(m,0,7)+bigerr};
    bool maybe=false;
    for(int f=0;f<3;++f){Row z=r; if(reduce(z,f))maybe=true;}
    if(!maybe)return false;
    Q v=d.P(m,k,k);
    if(v.lo<=100)return true; // same row implies a projected square below 1e-10
    Q D=d.P(0,k,k)-v+bigerr;
    if(D.lo<=0)return true;
    Q a=d.P(0,0,k)-d.P(m,0,k)+bigerr,b=d.P(0,7,k)-d.P(m,7,k)+bigerr;
    Row t={sq(a)/D,a*b/D};
    return feasible(d.g,r,t,{s-r.p-t.p,q-r.y-t.y});
}
bool single(Data &d,int i,int j,int k,Row&out){
    int m=1<<i;
    out={Q(0,scale),Q(-3*scale,3*scale)};
    if(d.P(0,i,i).lo<scale/100)return true;
    Q K=d.P(m,j,j)*d.P(m,k,k);
    Q T=2*d.P(0,j,k)-d.P(m,j,k)+smallerr;
    Q rad=K-sq(T);
    if(rad.hi<0)return false;
    if(K.lo<=0)return true;
    // Solve the two-dimensional Gram constraint separately for the
    // vacuum square and the product with the sum coordinate.
    auto get=[&](int h,array<Q,2> &res){
        Q a=d.P(m,0,h);
        Q B=d.P(m,0,j)*d.P(m,h,k)+d.P(m,0,k)*d.P(m,h,j)-a*d.P(m,j,k);
        Q R=d.P(m,0,0)*d.P(m,h,h)*K-sq(B);
        if(R.hi<0)return false;
        Q D=root(rad*R);
        Q elt=(a+(T*B-D)/K)/2,other=(a+(T*B+D)/K)/2;
        res={elt+smallerr,other+smallerr};
        return true;
    };
    array<Q,2> pp,yy;
    if(!get(0,pp)||!get(7,yy))return false;
    bool got=false;
    for(int z=0;z<3;++z)for(Q a:pp)for(Q b:yy){
        Row t={a,b};
        if(reduce(t,z)){
            out=got?Row{join(out.p,t.p),join(out.y,t.y)}:t;
            got=true;
        }
    }
    return got;
}
bool distinct_case(Data &d,int i,int j,int k){
    Row r,t,b;
    return single(d,i,j,k,r)&&single(d,j,i,k,t)&&single(d,k,i,j,b)&&feasible(d.g,r,t,b);
}
uint64_t cells=0;
int maxdepth=0;
struct Trial{int i,j,k;bool repeated;};
void search(Cell c,const vector<Trial>& todo,int depth){
    ++cells;maxdepth=max(depth,maxdepth);
    Data d(c);
    if(d.g.lo>1264*scale/100)return;
    vector<Trial> rest;
    for(auto v:todo)if(v.repeated?pair_case(d,v.i,v.j,v.k):distinct_case(d,v.i,v.j,v.k))rest.push_back(v);
    if(rest.empty())return;
    if(depth>=54 || cells>10000000){
        cerr<<"undecided ";for(auto a:c)cerr<<a.lo<<".."<<a.hi<<" ";
        auto z=rest.front();cerr<<z.i<<z.j<<z.k<<" repeated "<<z.repeated<<"\n";
        throw runtime_error("inconclusive");
    }
    int k=0;
    for(int j=1;j<3;++j)if(c[j].hi-c[j].lo>=c[k].hi-c[k].lo)k=j;
    auto l=c,r=c;
    l[k].hi=r[k].lo=(c[k].hi+c[k].lo)/2;
    require(c[k].lo<l[k].hi&&r[k].lo<c[k].hi);
    search(l,rest,depth+1);search(r,rest,depth+1);
}
int main(){
    costs();
    vector<Trial> cases;
    for(int i=1;i<=6;i++)for(int j=i+1;j<=6;j++)for(int k=1;k<=6;k++)if(k!=i && k!=j){
        cases.push_back({i,j,k,true});
        if(k>j)cases.push_back({i,j,k,false});
    }
    require(cases.size()==80);
    for(shape=0;shape<=1;++shape){
        setup();
        for(int face=0;face<3;++face){
            Cell c={Q(scale,3*scale/2),Q(scale,3*scale/2),Q(scale,3*scale/2)};
            c[face]=1;
            cells=0;maxdepth=0;
            search(c,cases,0);
            cout<<"frame "<<1+shape<<" face "<<1+face<<" certified, cells "<<cells<<" max depth "<<maxdepth<<endl;
        }
    }
}
