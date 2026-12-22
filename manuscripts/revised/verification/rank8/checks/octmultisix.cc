// Moment obstructions at q=64 for Q(sqrt(2),sqrt(3),sqrt(5)).
// Compile with c++ -std=c++17 -O3 octmultisix.cc -o octmultisix.
// Keep the assertions enabled.
#define OCTMULTIANTI_INCLUDE
#include "octmultianti.cc"
#include <sstream>
#include <unordered_map>
namespace six120 {
using namespace global120;
using anti120::mododd;
using anti120::powodd;
int bits(uint64_t x){
    int k=0;
    for(;x;x&=x-1)++k;
    return k;
}
constexpr int base=64;
constexpr F invrho={-1,-3,1,1};
int res(F a){
    return rem2(ll(a[0])+a[1]+a[2]+a[3],2)+2*rem2(ll(a[4])+a[5]+a[6]+a[7],2);
}
int pack3(F a){
    assert(res(a)==1);
    int u=invodd(a[0]+a[1]+a[2]+a[3],8);
    a=residue(u*a,8);
    int k=a[4]>>1;
    for(int i:{1,2,3,5,6,7})k=8*k+a[i];
    return k;
}
uint32_t pack4(F v){
    uint32_t a=0;
    for(int i=7;i>=0;i--)a=16*a+unsigned(v[i]);
    return a;
}
F normalodd(F a,int p){
    a=mododd(a,p);
    for(int u:a)if(u){
        int v=1;
        while(v*u%p!=1)++v;
        return mododd(v*a,p);
    }
    assert(false);return {};
}
struct Triple{
    F v,a,b;
    Triple operator*(const Triple& y)const{
        return {normal(mul(v,y.v,16),16),normalodd(prod(a,y.a),3),normalodd(prod(b,y.b),5)};
    }
    bool operator<(const Triple& y)const{return tie(v,a,b)<tie(y.v,y.a,y.b);}
};
struct Mask {
    F inv;
    int sig;
    F a,b;
};
struct ProjectiveClasses {
    array<Mask,512> masks;
    array<vector<int>,1<<20> coarse;
    unordered_map<uint32_t,vector<pair<F,F>>> H;
    int sigpi;
    void init(){
        assert(prod(rho,invrho)==2*one);
        sigpi=signature(rho);
        set<Triple> A={{one,one,one}};
        for(int i=4;i<11;i++){
           F t=generators[i];
           Triple u{normal(power(t,6,16),16),normalodd(powodd(t,18,3),3),normalodd(powodd(t,90,5),5)};
           while(!A.count(u)){
              auto old=A;
              for(auto y:old)A.insert(y*u);
              u=u*u;
           }
        }
        set<F> U;
        for(auto& v:A){
            H[pack4(v.v)].push_back({v.a,v.b});
            U.insert(normal(v.v,8));
        }
        cout<<"unit classes "<<H.size()<<" with odd projections "<<A.size()<<" reduction at eight "<<U.size()<<endl;
        assert(H.size()==32768&&U.size()==512);
        for(int m=0;m<512;m++){
            F v=one,a=one,b=one; int sig=0;
            for(int i=2;i<11;i++)if(m>>(i-2)&1){
                v=mul(v,generators[i],16);sig^=signature(generators[i]);
                if(i!=2)a=mododd(prod(a,generators[i]),3);
                if(i!=3)b=mododd(prod(b,generators[i]),5);
            }
            v=power(v,33,16);
            assert(res(v)==1);
            masks[m]={power(v,95,16),sig,powodd(a,3,3),powodd(b,15,5)};
            for(F w:U)coarse[pack3(mul(w,v,8))].push_back(m);
        }
    }
    bool negative(F a,int p,int m,int j)const{
        a=mododd(prod(a,powodd(rho,j*(p==3?3:15),p)),p);
        for(int g=1;g<8;g++){
            int u=(p==3?(m&1):((m>>1)&1))?sign(g,p==3?1:4):1;
            if(mododd(u*act(g,a)+a,p)==F{})return true;
        }
        return false;
    }
    // The residue z has had rho^n removed.
    bool good(F z,int n,bool induction)const{
        if(res(z)!=1)return false;
        for(int m:coarse[pack3(z)]){
            const auto& t=masks[m];int s=t.sig^((n&1)?sigpi:0);
            if((s==0||s==255)!=induction)continue;
            F w=normal(mul(residue(z,16),t.inv,16),16);
            auto it=H.find(pack4(w));
            if(it==H.end())continue;
            for(auto& [a,b]:it->second){
                F u=mododd(prod(a,t.a),3);
                if(induction){
                   F v=mododd(prod(b,t.b),5);
                   if(negative(u,3,m,n)&&negative(v,5,m,n))return true;
                }else if((m&1)||tr(prod(u,powodd(rho,3*n,3)))%3==0)return true;
            }
        }
        return false;
    }
};
ProjectiveClasses C;
struct Filtration{
    int q,h;
    array<F,64> lead{};
    uint64_t used=0;
    // Binomial change to powers of x-1.
    static F basis_shift(F a){
        for(int i:{0,4}){
            a[i]+=a[i+1]+a[i+2]+a[i+3];
            a[i+1]+=2*a[i+2]+3*a[i+3];
            a[i+2]+=3*a[i+3];
        }
        return a;
    }
    int pos(F a)const{
        int b=64;
        for(int i=0;i<8;i++){
            int v=rem2(a[i],q);
            if(v)b=min(b,8*ord2(v)+2*(i%4)+i/4);
        }
        return b;
    }
    int reduce(F& v)const{
        int a=pos(v);
        while(a<64&&(used>>a&1)){
            v=residue(v-lead[a],q);a=pos(v);
        }
        return a;
    }
    void add(F v,int p){used|=1ull<<p;lead[p]=v;}
    void init(const Lattice& L,int h){
        this->q=L.q;this->h=h;used=0;
        for(F a:L.a){
            F v=basis_shift(a);
            for(int m=1;m<q;m*=2){
                F u=m*v;int z=reduce(u);
                if(z<64)add(u,z);
            }
        }
        assert(bits(used)==8*ord2(q)-L.length());
    }
    bool possible(int p)const{
        for(int i=0;i<h/2;i++){
            int j=h-1-i;
            int a=2*i,b=2*j;
            int d=bits((used>>a)&3)+bits((used>>b)&3);
            if(d>2||d+(a<p)+(a+1<p)+(b<p)+(b+1<p)<2)return false;
            // Dimensions of complementary layers add to two.
        }
        return true;
    }
};
struct Search {
    int q,j,h;
    Basis gram;
    set<Basis> O;
    Filtration V;
    Search(int e,int j):q(1<<e),j(j),h(4*e-j){}
    int form(F a,F b)const{
        int z=0;
        for(int i=0;i<8;i++)for(int k=0;k<8;k++)z+=a[i]*b[k]*gram[i][k];
        return z;
    }
    void visit(const Lattice& L,int k,int p){
        if(k==0){O.insert(L.a);return;}
        int mask[8]={};
        for(int i=0;i<8;i++)for(int l=0;l<8;l++){
            int z=form(L.a[i],L.a[l]);
            assert(z%q==0);
            mask[i]|=(L.a[i][l]&1)<<l;
            mask[i]|=((z/q)&1)<<(8+l);
        }
        int syn=0;
        for(int t=1;t<256;t++){
            syn^=mask[ord2(t)];if(syn)continue;
            F v{};
            for(int g=t^(t>>1);g;g&=g-1)v=v+L.a[ord2(g)];
            v=half(v);
            if(!scalar(v)||form(v,v)%q)continue;
            F u=Filtration::basis_shift(v);
            int z=V.reduce(u);
            if(z>=p)continue;
            if(k>1&&bits(((1ull<<z)-1)&~V.used)<k-1)continue;
            V.add(u,z);
            if(V.possible(z)){
                Lattice K=L;assert(K.add(v));
                bool ok=K.contains(mul(v,v,q));
                for(F a:L.a)if(ok&&!K.contains(mul(v,a,q)))ok=false;
                if(ok)visit(K,k-1,z);
            }
            V.used^=1ull<<z;
        }
    }
    void run(F w){
        Data d(j,q);
        F b=mul(d.factor,w,q);
        for(int i=0;i<8;i++)for(int k=0;k<8;k++)gram[i][k]=rem2(pairing(table[i][k],b),q);
        Lattice L(q);
        for(F a:basis)L.add(mul(a,power(piK,h),q));
        F inv=power(w,6*q-1,q);
        for(F y:d.translates(w))L.add(mul(y,inv,q));
        bool ch=true;
        while(ch){
            ch=false;
            auto a0=L.a;
            for(F a:a0){
                if(!scalar(a))return;
                for(F c:a0){
                    if(form(a,c)%q)return;
                    ch|=L.add(mul(a,c,q));
                }
            }
        }
        V.init(L,h);assert(L.length()>=h);
        visit(L,L.length()-h,2*h);
    }
};
set<Basis> orders(int j){
   auto V=global120::classes(16);
   set<F> B;
   for(F w:V[j])if(C.good(w,j,true))B.insert(w);
   auto X=global120::reduce(B,Data(j,16));
   cout<<"j "<<j<<" after odd tests "<<B.size()<<" spans "<<X.size();
   for(int m=32;m<=base;m*=2){
       X=lift(X,Data(j,m));
       cout<<" "<<X.size();
   }
   cout<<endl;
   Search S(ord2(base),j);
   for(F w:X)S.run(w);
   cout<<"orders "<<S.O.size()<<endl;
   return S.O;
}
struct Support{ int mask,d,g; };
vector<Support> supports(){
    vector<Support> V;
    for(int m=2;m<256;m+=2){
        int a=ord2(m),w=0;
        for(int g=0;g<8;g++){
            bool ok=true;
            for(int i=1;i<8;i++)if((m>>i&1)&&sign(g,i)!=sign(g,a))ok=false;
            if(ok)w|=1<<g;
        }
        int r=0;
        for(int i=1;i<8;i++){
            bool ok=true;
            for(int g=0;g<8;g++)if((w>>g&1)&&sign(g,i)!=sign(g,a))ok=false;
            if(ok)r|=1<<i;
        }
        if(m==r)V.push_back({m,bits(m),ord2(bits(w))});
    }
    assert(V.size()==43);return V;
}
Basis orbit_order(Basis A){
    Lattice W(base);
    for(int g=0;g<8;g++)for(F a:A)W.add(act(g,a));
    return W.a;
}
vector<F> kernel(const Basis& W,int mask){
    constexpr int m=8*base;
    Lattice L(m);int d=0;
    int indices[8];
    for(int i=0;i<8;i++)if((mask>>eta[i])&1)indices[d++]=i;
    for(F a:W){
        auto y=radical(a); F x{};
        for(int i=0;i<d;i++)x[i]=rad[indices[i]]*y[indices[i]];
        L.add(x);
    }
    F root2=basis[3]-3*x,root3=basis[2]-2*one,root5=2*phi-one;
    F t[8]={one,root5,root3,prod(root3,root5),root2,prod(root2,root5),prod(root2,root3),prod(prod(root2,root3),root5)};
    vector<F> R;
    for(int k=0;k<d;k++){
        F z{};
        for(int i=k;i>=0;i--){
            int u=i==k?m:0;
            for(int l=i+1;l<=k;l++)u-=L.a[i][l]*z[l];
            assert(u%L.a[i][i]==0);
            z[i]=u/L.a[i][i];
            assert(abs(z[i])<=(m<<8));
        }
        F v{};
        for(int i=0;i<d;i++)v=v+z[i]*t[indices[i]];
        v=half(half(v));
        assert((mask&1)||tr(v)==0);
        for(F w:W)assert(pairing(residue(v,base),w)%base==0);
        R.push_back(v);
    }
    return R;
}

constexpr int P=1<<20;
F scaled(int k,F a){
    for(auto& u:a)u=rem2(ll(k)*u,P);
    return a;
}
F divide(F a){
    assert(!res(a));
    return residue(half(prod(invrho,residue(a,P))),P);
}
void cut(vector<F>& R){
    // Intersect with rho O and divide all generators by rho.
    for(int a:{1,2}){
        int i=0;while(i<int(R.size())&&!(res(R[i])&a))++i;
        if(i<int(R.size())){
            for(int k=0;k<int(R.size());k++)
                if(k!=i&&(res(R[k])&a))R[k]=residue(R[k]-R[i],P);
            R[i]=residue(2*R[i],P);
        }
    }
    for(F& v:R)v=divide(v);
}
int leading(F w){
    F y=Filtration::basis_shift(residue(w,P));
    int k=1000;
    for(int i=0;i<8;i++)if(int a=rem2(y[i],P))
       k=min(k,8*ord2(a)+2*(i%4)+i/4);
    return k;
}
vector<int> adapt(vector<F>& R){
    int d=int(R.size());
    vector<int> v(d);
    for(int i=0;i<d;i++)v[i]=leading(R[i]);
    for(int i=0;i<d;){
        int t=min_element(v.begin()+i,v.end())-v.begin();
        swap(R[t],R[i]);swap(v[t],v[i]);assert(v[i]<152);
        bool ok=true;
        for(int j=0;j<i;j++)if((v[i]-v[j])%8==0){
            R[i]=residue(R[i]-scaled(1<<((v[i]-v[j])/8),R[j]),P);
            int k=leading(R[i]);assert(k>v[i]&&k<160);v[i]=k;ok=false;break;
        }
        if(ok)++i;
    }
    for(int i=0;i<d;i++)v[i]/=2;
    return v;
}
struct Slice {
    F x;
    vector<F> R;
    vector<int> v;
    bool empty=false;
    Slice(vector<F> A,int n,bool induction=false):R(move(A)){
        v=adapt(R);
        if(v.empty()||v[0]!=0||res(R[0])==2){empty=true;return;}
        x=R.front();
        // A one-dimensional section has no second residue direction.
        if(v.size()>1&&v[1]==0){
            assert(res(R[1])==2);
            if(res(x)==3)x=x+R[1];
            R[1]=2*R[1];v[1]+=4;
        }
        if(res(x)!=1){empty=true;return;}
        R.erase(R.begin());v.erase(v.begin());
        if(!induction)return;
        assert(n==0||n==2);
        F factor=n?prod(rho,rho):one;
        auto odd=[&](F a){
            int u=tr(prod(factor,residue(a,2*base)));
            assert(u%base==0);return rem2(u/base,2);
        };
        int i=0;while(i<int(R.size())&&!odd(R[i]))++i;
        if(i<int(R.size())){
            if(!odd(x))x=x+R[i];
            for(int k=0;k<int(R.size());k++)if(k!=i&&odd(R[k]))R[k]=R[k]+R[i];
            R[i]=2*R[i];v=adapt(R);
        }
        if(!odd(x))empty=true;
    }
    // Split the affine lattice into cosets on which z mod 16 is constant.
    template<class Fn>bool rec(int i,F z,Fn& f){
        if(i==int(R.size()))return f(z);
        int k=max(0,(19-v[i])/4);
        for(int a=0;a<(1<<k);a++){
            if(rec(i+1,z,f))return true;
            z=residue(z+R[i],P);
        }
        return false;
    }
    template<class Fn>bool each(Fn f){return !empty&&rec(0,x,f);}
    void shrink(){
        for(int i=0;i<int(R.size());i++)while(v[i]<16){
            R[i]=residue(2*R[i],P);v[i]+=4;
        }
    }
};
vector<F> strip(vector<F> R,int j){
    for(int h=0;h<j;h++)for(auto& x:R)x=divide(x);
    return R;
}
bool odd_possible(const vector<F>& R,int j){
    Slice T(strip(R,j),j);
    return T.each([&](F z){return C.good(z,j,false);});
}
bool parity(F x,int j){
    constexpr int p=2*base;
    F b=residue(x,p);
    if(!scalar(b)||rem2(tr(b),p)!=base)return false;
    for(int k=0;k<j;k++)x=divide(x);
    x=residue(x,p);
    if(res(x)!=1)return false;
    F inv=power(x,6*p-1,p);
    Basis U=Data(j,p).translates(x);
    for(F& u:U)u=mul(u,inv,p);
    Lattice L(p);
    L.add(b);
    while(true){
        Basis H=L.a;
        for(F v:H)for(F u:U)L.add(mul(v,u,p));
        if(L.a==H)break;
    }
    for(F a:L.a){
        int r=rem2(tr(a),p);assert(r%base==0);
        for(int k=0;k<j;k++)a=divide(a);
        if(r/base!=res(a))return false;
    }
    return true;
}
bool parity_possible(const vector<F>& V,int j){
    for(int i=0;i<256;i++){
       F v{};
       for(int k=0;k<8;k++)if((i>>k)&1)v=v+V[k];
       if(parity(v,j))return true;
    }
    return false;
}

constexpr int full_count=377;
const char* words=R"(
1 2 3 4 5 6 7 111 114 144 444 477 245 116 223 234 123 337 335 146 127 367 112 457 233 667
126 156 366 346 345 246 235 222 445 256 166 236 117 357 113 137 244 266 556 224 557 567 333
255 237 124 466 155 125 677 355 145 577 122 377 247 347 555 456 177 467 135 446 455 777 225
447 336 277 136 167 356 147 267 134 566 344 157 666 334 115 257 226 227 133 1111 1114 1144
1444 4444 4456 1334 6777 2577 1557 2345 3777 1357 1347 2457 2247 2355 4777 3466 1666 2567
2257 3677 3477 4677 1667 3566 4466 2455 2255 1777 2666 1237 1255 1577 2777 2224 1122 1335
1227 2227 3346 1125 3366 3344 1455 2277 3556 3333 1126 2366 1113 1244 3445 2556 4555 1466
2357 4467 4557 11111 11114 11144 11444 14444 44444 11467 55777 15777 23355 11245 34667 13777
45677 11135 12267 22225 23777 22446 11113 11566 22245 11234 15567 12556 35557 13367 35566
13446 35667 67777 24667 11124 13555 14456 22455 35567 22336 33335 11344 14557 22477 22447
23667 34457 12237 11377 12467 22457 11347 12334 34557 111111 111114 111144 111444 114444
144444 444444 112256 112347 144455 112445 114457 113556 333356 223447 133457 111157 666677
266667 255566 226677 113677 337777 455666 344577 555567 333667 134577 223446 223667 124577
115577 233577 133566 113446 233347 122346 115667 333347 235556 445577 113337 113356 166777
1111111 1111114 1111144 1111444 1114444 1144444 1444444 4444444 1122477 2335556 1177777
1244457 2447777 2224777 1123667 1135557 1133345 1234444 1444666 1144557 1233346 1111344
3345566 4566777 1444577 3444466 1233356 1111125 5555567 1355577 1224666 11111111 11111114
11111144 11111444 11114444 11144444 11444444 14444444 44444444 44555677 11222444 22333345
12244445 11144445 22222226 22236666 23355566 11134567 22244666 11124567 12223337 11114566
23444445 33344446 111111111 111111114 111111144 111111444 111114444 111144444 111444444
114444444 144444444 444444444 224455677 116666777 444456666 111111112 112244456 112222255
233445677 122444567 111113346 334456777 1111111111 1111111114 1111111144 1111111444
1111114444 1111144444 1111444444 1114444444 1144444444 1444444444 2333344567 1111233455
1144455667 1113366677 1245555666 1223446777 11111111111 11111111114 11111111144 11111111444
11111114444 11111144444 11111444444 12222333357 34445555567 14567777777 111111111111
111111111114 111111111144 111111111444 111111114444 111111144444 223345566666 222233456677
1111111111111 1111111111114 1111111111144 1111111111444 1111111114444 1111122345677
11111111111111 11111111111114 11111111111144 11111111111444 11111111114444 11222222233567
111111111111111 111111111111114 111111111111144 111111111111444 1111111111111111
1111111111111114 1111111111111144 1111111111111444
)";

using U=uint32_t;
constexpr int M=16,Q=1<<M;
static_assert(Q==16*base*base);
F mulp(const F& a,const F& b,int p){
    // Unsigned arithmetic wraps only at multiples of p.
    U R[2][7]={};
    for(int i=0;i<4;i++)for(int k=0;k<4;k++){
        U x=U(a[i])*U(b[k]),y=U(a[i+4])*U(b[k+4]);
        U z=(U(a[i])+U(a[i+4]))*(U(b[k])+U(b[k+4]));
        R[0][i+k]+=x+y;R[1][i+k]+=z-x;
    }
    for(int k=0;k<2;k++)for(int i=6;i>=4;i--){
        R[k][i-4]-=R[k][i];R[k][i-2]+=4*R[k][i];
    }
    F v;
    for(int i=0;i<8;i++)v[i]=int(R[i/4][i%4]&(p-1));
    return v;
}
struct Powers {
    Basis ratios[40];
    F fac[40]{};
    vector<array<int,2>> pair;
    vector<int> pos,limit;
    void init(){
        Basis t;for(int g=0;g<8;g++)t[g]=half(prod(act(g,rho),invrho));
        F u=prod(rho,rho),v=half(prod(u,u));
        for(int n=0;n<40;n++){
            if(n<2)fac[n]=n?u:one;
            else fac[n]=mulp(fac[n-2],v,P);
            for(int g=0;g<8;g++)ratios[n][g]=n?mulp(ratios[n-1][g],t[g],P):one;
        }
        map<string,int> index={{"",0}};
        pos={0};limit={8};
        for(int i=1;i<8;i++)index[to_string(i)]=i;
        istringstream f(words);string word;
        while(f>>word){
            int k=0;
            string u;
            for(char c:word){
                int b=c-'0';assert(b>0&&b<8);
                u+=c;
                if(!index.count(u)){
                    index.emplace(u,8+pair.size());
                    pair.push_back({k,b});
                }
                k=index.at(u);
            }
            pos.push_back(k);limit.push_back(8+pair.size());
        }
        assert(pos.size()==full_count&&pair.size()<700);
    }
} powers;
template<int D> using Moment=array<U,D>;
template<int D>struct Space{
    array<Moment<D>,D> B{};
    Space(){for(int i=0;i<D;i++)B[i][i]=Q;}
    bool solve(Moment<D> z,bool add){
        for(int i=0;i<D;i++)if((z[i]&=Q-1)){
            U h=z[i]&-z[i],d=B[i][i];
            if(h<d){
                if(!add)return false;
                U a=invodd(int(z[i]/h),Q);
                for(int j=i;j<D;j++){
                    U v=(a*z[j])&(Q-1);
                    z[j]=B[i][j]-(d/h)*v;
                    B[i][j]=v;
                }
            }else{
                U a=z[i]>>ord2(d);
                for(int j=i+1;j<D;j++)z[j]-=a*B[i][j];
            }
        }
        return true;
    }
};
template<int D>Moment<D> moment(F z,int n,int g){
    int den=2+n/2-g;
    assert(den>=0&&den<M&&n<40&&res(z)==1);
    int p=1<<(M-den);
    z=residue(z,p);
    F zz=mulp(powers.fac[n],mulp(z,z,p),p),r=z;
    for(int k=1;k<=M-den+1;k++)r=mulp(z,mulp(r,r,p),p);
    assert(mulp(r,z,p)==one);
    F Y[708];Y[0]=one;
    for(int i=1;i<8;i++){
        F x=mulp(act(i,z),powers.ratios[n][i],p);
        Y[i]=residue(mulp(x,r,p)-one,p);
    }
    // The row pairing with zz for T=Tr/4.
    F L;
    for(int i=0;i<4;i++){L[i]=2*zz[i]+zz[i+4];L[i+4]=zz[i]+3*zz[i+4];}
    for(int h:{0,4}){
        int a=L[h],b=L[h+1],c=L[h+2],d=L[h+3];
        L[h]=a+2*c;L[h+1]=2*b+7*d;L[h+2]=2*a+7*c;L[h+3]=7*b+26*d;
    }
    for(int h=8;h<powers.limit[D-1];h++){
        auto t=powers.pair[h-8];
        Y[h]=mulp(Y[t[0]],Y[t[1]],p);
    }
    Moment<D> w{};
    for(int i=0;i<D;i++){
        const F& x=Y[powers.pos[i]];
        U v=0;
        for(int k=0;k<8;k++)v+=U(L[k])*U(x[k]);
        w[i]=(v&(p-1))<<den;
    }
    return w;
}
// Split admissible global classes mod 8 by their residues mod rho^6.
struct Cosets {
    struct Piece {
        F first{};
        Lattice H{8};
        int n=0;
    };
    array<Piece,4096> T;
    int key6(F a)const{
        auto w=Filtration::basis_shift(residue(a,8));
        int z=0;
        for(int i=0;i<8;i++){
            int m=i%4<2?4:2;
            z=m*z+rem2(w[i],m);
        }
        return z;
    }
    void init(){
        for(int k=0;k<(1<<20);k++)if(!C.coarse[k].empty()){
            int a=k;F x{};
            for(int i:{7,6,5,3,2,1}){x[i]=a&7;a>>=3;}
            x[4]=2*a+rem2(x[5]+x[6]+x[7],2);
            x[0]=rem2(1-x[1]-x[2]-x[3],8);
            assert(pack3(x)==k);
            for(int j:{1,3,5,7}){
                F y=residue(j*x,8);
                auto& G=T[key6(y)];
                if(G.n++==0)G.first=y;
                G.H.add(y-G.first);
            }
        }
        int c=0;
        for(auto& G:T)if(G.n){assert(G.n==(1<<(24-G.H.length())));c++;}
        assert(c==512);
    }
} cosets;
template<int D>struct Solver{
    Space<D> B;
    Moment<D> ref{};
    int hits=0;
    void mahler(const vector<F>& R,const vector<int>& v,F x,int n,int g,int i,int m,bool ind=false){
        if(i==int(R.size())){
            auto w=moment<D>(x,n,g);
            if(ind)for(int a=0;a<D;a++)w[a]-=ref[a];
            B.solve(w,true);
            return;
        }
        assert(v[i]>0);
        for(int k=0;k*(4+v[i])-4*bits(k)<m;k++){
            mahler(R,v,x,n,g,i+1,m-k*(4+v[i])+4*bits(k),ind);
            x=residue(x+R[i],P);
        }
    }
    void exact(Slice S,int n,int g,bool ind){
        Slice T=S;T.shrink();
        S.each([&](F x){
            if(!C.good(x,n,ind))return false;
            if(ind){
                if(hits==0)ref=moment<D>(x,n,0);
                ++hits;
            }
            mahler(T.R,T.v,x,n,g,0,4*(M-2+g)-2*n,ind);
            return false;
        });
    }
    void smooth(vector<F> R,F x,int n,int g,int m){
        auto& G=cosets.T[cosets.key6(x)];
        if(!G.n)return;
        F a=residue(x-G.first,8);
        auto K=R;
        for(auto& y:K)y=residue(y,8);
        int d=R.size();
        for(int i=0;i<8;i++){
            auto& t=G.H.a[i];
            for(int u=1;u<t[i];u*=2){
                int h=0;while(h<d&&!(K[h][i]&u))h++;
                if(h==d){if(a[i]&u)return;continue;}
                if(a[i]&u){a=residue(a+K[h],8);x=residue(x+R[h],P);}
                for(int k=0;k<d;k++)if(k!=h&&(K[k][i]&u)){
                    K[k]=residue(K[k]+K[h],8);R[k]=residue(R[k]+R[h],P);
                }
                K[h]=residue(2*K[h],8);R[h]=residue(2*R[h],P);
            }
            a=residue(a-(a[i]/t[i])*t,8);
            for(auto& y:K)y=residue(y-(y[i]/t[i])*t,8);
        }
        auto v=adapt(R);assert(v[0]>=6);
        mahler(R,v,x,n,g,0,m);
    }
    void split(vector<F>& R,const vector<int>& v,F x,int n,int g,int i,int m){
        if(i==int(R.size()))return smooth(R,x,n,g,m);
        F y=R[i];int k=max(0,(9-v[i])/4);
        R[i]=scaled(1<<k,y);
        for(int b=0;b<(1<<k);b++){
            split(R,v,x,n,g,i+1,m);
            x=residue(x+y,P);
        }
        R[i]=y;
    }
    void small(const Support& S,F a){
        int h=ord2(S.mask);
        int r=find(eta.begin(),eta.end(),h)-eta.begin();
        int k=ord2(lowbit(abs(radical(a)[r])))-2;
        assert(k>=0&&k<=10);
        U c=U(rad[r])<<(2*k);
        U Y[708];Y[0]=1;
        for(int k=1;k<8;k++)Y[k]=U(sign(k,h)-1);
        for(int i=8;i<powers.limit[D-1];i++){
            auto t=powers.pair[i-8];
            Y[i]=Y[t[0]]*Y[t[1]];
        }
        Moment<D> w;
        for(int i=0;i<D;i++)w[i]=c*Y[powers.pos[i]];
        B.solve(w,true);
    }
    void rows(const Support& S,vector<F> R,int j){
        if(S.d==1)return small(S,R[0]);
        for(int n=0;n<2*(M-2+S.g);n++){
            Slice T(R,n);
            if(!T.empty){
                assert(n>=j);
                if(n==j)exact(T,n,S.g,false);
                else split(T.R,T.v,T.x,n,S.g,0,4*(M-2+S.g)-2*n);
            }
            cut(R);
        }
    }
    bool passes(Basis W,int j,const vector<Support>& V){
        exact(Slice(strip(kernel(W,255),j),j,true),j,0,true);
        if(!hits)return false;
        for(auto s:V)rows(s,kernel(W,s.mask),j);
        return B.solve(ref,false);
    }
};

void check(){
    C.init();powers.init();cosets.init();
    auto V=supports();
    auto all=orders(0);
    set<Basis> W;
    for(auto A:all)W.insert(orbit_order(A));
    assert(all.size()==1320&&W.size()==472);
    int first=0,second=0,last=0;
    for(const auto& w:W){
        if(!odd_possible(kernel(w,254),0)&&!parity_possible(kernel(w,255),0)){
            ++first;
            continue;
        }
        if(!Solver<192>().passes(w,0,V)){
            ++second;
            continue;
        }
        assert(!Solver<full_count>().passes(w,0,V));
        ++last;
    }
    cout<<"spans "<<W.size()<<" exclusions "<<first<<" "<<second<<" "<<last<<endl;
    assert(first==211&&second==259&&last==2);
}
}
#ifndef OCTMULTISIX_INCLUDE
int main(){
    prepare();
    six120::check();
}
#endif
