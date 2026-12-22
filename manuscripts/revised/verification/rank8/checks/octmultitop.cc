// Highest dyadic level at q=64 in Q(sqrt(2),sqrt(3),sqrt(5)).
// Compile with c++ -std=c++17 -O3 octmultitop.cc, assertions enabled.
#ifndef OCTMULTISIX_INCLUDE
#define OCTMULTISIX_INCLUDE
#include "octmultisix.cc"
#endif
namespace top120{
using namespace six120;
const set<int> ids={225,241,1120,1145,1147,1149,1151,1195,1197};
constexpr F special={0,0,0,4,0,4,0,0};
const set<F> minima={
 {0,0,0,0,0,0,0,16},
 {0,0,0,0,0,0,8,8},
 {0,0,0,0,0,0,16,0},
 {0,0,0,0,0,8,0,8},
 {0,0,0,0,0,8,8,0},
 {0,0,0,0,0,16,0,0},
 {0,0,0,2,0,4,8,4},
 {0,0,0,8,0,0,0,8},
 {0,0,0,8,0,2,0,4},
 {0,0,0,8,0,8,0,0},
 {0,0,2,2,2,2,0,0},
 {0,0,4,2,0,4,0,0},
 {0,2,0,2,0,2,0,4},
 {0,2,0,4,0,0,0,8},
 {0,4,0,0,0,0,0,4},
 {0,4,0,2,0,8,0,0}
};
bool dominates(F a,F b){
    for(int i=0;i<8;i++)if(a[i]<b[i])return false;
    return true;
}
Basis root;
F im,zeta8;
void setup(){
    for(int i=0;i<8;i++){
        F u=one;
        if(i&1)u=prod(u,basis[2]-2*one);
        if(i&2)u=prod(u,basis[3]-3*x);
        if(i&4)u=prod(u,2*phi-one);
        root[i]=u;
    }
    int c=1;
    while((15ll*c*c+1)%32768)c+=4;
    im=residue((-c)*root[5],16384);
    zeta8=residue(half(root[2]-c*root[7]),16384);
    assert(mulp(zeta8,zeta8,16384)==im);
}
Basis modes(F a,int m){
    Basis v{};
    for(int g=0;g<8;g++){
        F y=residue(act(g,a),m);
        for(int i=0;i<8;i++)v[i]=v[i]+sign(i,g)*y;
    }
    for(auto& b:v)b=residue(b,m);
    return v;
}
// Subrings of the central image modulo sixteen.
using Images=set<Basis>;
Images images(Basis W){
    set<Basis> off;Data d(2,16);
    Slice O(strip(kernel(W,254),2),2);
    O.each([&](F y){
        if(C.good(y,2,false)){
            Lattice L(16);
            for(auto v:d.translates(residue(y,16)))L.add(v);
            off.insert(L.a);
        }
        return false;
    });
    Slice S(strip(kernel(W,255),2),2,true);
    Images out;
    S.each([&](F b){
        if(!C.good(b,2,true))return false;
        b=residue(b,16);
        F inv=power(b,95,16);assert(mul(inv,b,16)==one);
        for(auto& K:off){
            Lattice L(16);
            for(auto t:d.translates(b))L.add(mul(t,inv,16));
            for(auto t:K)L.add(mul(t,inv,16));
            while(true){
                auto B=L.a;
                for(auto z:B)for(auto w:B)L.add(mul(z,w,16));
                if(B==L.a)break;
            }
            out.insert(L.a);
        }
        return false;
    });
    return out;
}
// Integrality on A and the extra divisibility on square-zero inputs.
Lattice equations(Basis W){
    Lattice A(64),L(512);
    for(auto v:W)A.add(v);
    auto add=[&](F z){
        Basis f=modes(z,512);
        for(int k=0;k<8;k++){
            F y{};
            for(int i=1;i<8;i++)y[i]=f[i][k];
            L.add(y);
        }
    };
    for(auto v:W)add(2*v);
    for(int s=0;s<256;s++){
        F v{};
        for(int i=0;i<8;i++)if(s>>i&1)v=v+W[i];
        auto a=mulp(v,v,256);
        if(residue(a,4)==F{}&&A.contains(half(half(a))))add(v);
    }
    for(int i=1;i<8;i++)assert(L.contains(128*basis[i]));
    return L;
}
constexpr F cost={0,288,353,204,447,129,158,91};
struct Lists{
    Lattice L;
    set<F> all;
    explicit Lists(Basis W):L(equations(W)){visit(7,0,F{});}
    // n_i=16m_i.
    void visit(int i,int weight,F n){
        if(weight>173*16)return;
        if(i==0){if(weight>0)all.insert(n);return;}
        auto& v=L.a[i];int t=0;
        for(int k=i+1;k<8;k++)t+=v[k]*n[k];
        for(int j=0;j<=16;j++)if((t+v[i]*j)%128==0){
            n[i]=j;visit(i-1,weight+j*cost[i],n);
        }
    }
};
struct Diagonal{
    static constexpr int den=1<<19;
    Rows<64> H;
    void init(int E){
        Rows<64> R;
        for(int i=1;i<8;i++)if(E>>i&1)for(int j=i;j<8;j++)if(E>>j&1){
            Row<64> x{};
            for(int g=0;g<8;g++)for(int k=0;k<8;k++)
                x[g*8+k]=(sign(i,g)+sign(j,g))*root[i^j][k];
            R.push_back(x);
        }
        H=echelon(R,den);
    }
    bool test(F a,F t,int d)const{
        Row<64> x{};
        for(int g=0;g<8;g++){
            F b=a+act(g,a);
            for(int k=0;k<8;k++)x[g*8+k]=rem2(ll(b[k])*t[g]*(den/d),den);
        }
        for(int i=0;i<64;i++){
            auto& r=H[i];
            if(x[i]%r[i])return false;
            for(int k=i+1;k<64;k++)x[k]=rem2(x[k]-ll(x[i]/r[i])*r[k],den);
        }
        return true;
    }
    bool test(const Images& U,F n){
        F t{};int E=0,u=64;
        for(int i=1;i<8;i++){
            if(n[i])E|=1<<i;
            for(int g=0;g<8;g++)t[g]+=n[i]*sign(i,g);
        }
        if(H.empty())init(E);
        for(int z:t)u=gcd(u,z);
        for(int& z:t)z/=u;
        int d=min(16,64/u);
        for(auto& R:U){
            bool ok=true;
            for(auto a:R)if(!test(a,t,d)){ok=false;break;}
            if(ok)return true;
        }
        return false;
    }
} diag[256];
// Encoding eight times the two numerators for one column.
constexpr Basis rows={{
    {0,0,0,0,0,0,4,4}, {0,0,1,1,1,1},
    {2,2}, {0,0,-1,-1,1,1},
    {0,0,0,0,0,0,-4,4}, {0,0,1,-1,1,-1},
    {2,-2}, {0,0,-1,1,1,-1}
}};
F at(int i,int j,int m){
    F z{},u=one;
    for(int l=0;l<4;l++){
        z=z+rows[4*j+l][i]*u;
        u=mulp(u,zeta8,m);
    }
    return residue(z,m);
}
using Vec=Row<15>;
constexpr int mod=1024;
Rows<15> local_rows(Basis W){
    Rows<15> T;
    for(auto d:rows){
        Vec r{},s{};
        for(int i=0;i<7;i++){
            r[i+7]=d[i]*(mod/8);
            s[i]=(i==6?1:2)*d[i]*(mod/16);
        }
        T.push_back(r);T.push_back(s);
    }
    for(int j:{0,4}){
        F l[3]={rows[j]+rows[j+1]+rows[j+2]+rows[j+3],
                rows[j+1]+rows[j+3],rows[j+2]+rows[j+3]};
        for(int i=0;i<3;i++){
            Vec r{};
            for(int k=0;k<7;k++)r[k+7]=l[i][k]*(mod/16);
            if(i==2)r[14]=mod/2;
            T.push_back(r);
        }
    }
    for(int f=0;f<2;f++){
        Basis B;
        for(int r=0;r<8;r++){
            F a=at(r,0,mod),b=act(4,at(r,1,mod));
            B[r]=residue(f?a+b:prod(phi,a)+prod(one-phi,b),mod);
        }
        for(F a:W){
            F z=residue(act(5,mulp(a,a,mod)),mod);
            Vec r{},s{};
            for(int k=0;k<8;k++){
                int p=tr(mulp(B[k],a,mod)),h=tr(mulp(B[k],z,mod));
                if(k==7){
                    r[14]=128*p;
                    s[14]=64*(p-h);
                }else{
                    r[k+7]=2*p;
                    s[k]=(k==6?1:2)*p;
                    s[k+7]=-h;
                }
            }
            T.push_back(r);T.push_back(s);
        }
    }
    return echelon(T,mod);
}
bool rotation(Vec u){
    Basis a{},b{},inv{};
    for(int h=0;h<2;h++){
        F r=64*at(7,h,16384),s=r;
        for(int i=0;i<7;i++){
            auto x=at(i,h,16384);
            r=r+u[i+7]*x;s=s+((i==6?1:2)*u[i])*x;
        }
        r=residue(r,16384);s=residue(s,16384);
        for(int k=0;k<8;k++){
            assert((r[k]|s[k])%8==0);
            r[k]/=8;s[k]/=8;
        }
        for(int g=0;g<4;g++){
            int j=4*h+g;
            a[j]=residue(divide(divide(act(g,r))),256);
            b[j]=residue(act(g,s),256);
            inv[j]=power(a[j],1535,256);
            assert(mul(a[j],inv[j],256)==one);
        }
    }
    for(int t:{0,4})for(int g=1;g<8;g++){
        F v{};
        for(int h=t;h<t+4;h++)v=v+mul(b[h],mul(a[h^g],inv[h],256),256);
        if(residue(v,256)!=F{})return false;
    }
    return true;
}
void low(int id,Basis A){
    auto R=local_rows(A);auto H=R;
    // qY_8,qv,qX_8,qr as last four variables.
    for(auto& v:H){swap(v[2],v[10]);swap(v[6],v[11]);swap(v[9],v[12]);}
    H=echelon(H,mod);
    constexpr Vec fixed={0,0,-32,0,0,0,64,0,0,8,0,0,0,-28,1};
    Vec u=fixed;
    int count=0,left=0;
    // Enumerate the projected tuple, then the full lifts of the exception.
    auto rec=[&](auto&& self,int i,bool all)->void{
        if(i<0){
            ++left;assert(!rotation(u));return;
        }
        if(!all&&i==9){
            assert((u[10]+u[11])%16==0&&u[11]%8==0);
            assert((u[12]-8)%16==0&&(u[13]-4)%8==0);
            ++count;return;
        }
        const auto& r=(all?R:H)[i];
        int d=r[i],x=inner_product(r.begin()+i+1,r.end(),u.begin()+i+1,0);
        if(x%d)return;
        int l,h;
        if(all){
            int m=i%7==1||i%7==4?48:64;
            h=i>=7?m:m-abs(u[i+7]);l=-h;
            if(fixed[i])l=h=fixed[i];
        }else{
            l=i==13?-32:i==11?max(2*u[13],-4*u[13])-64:i==10?-64+abs(u[12]):-64;
            h=i==13?63:i==10?64-abs(u[12]):64;
        }
        int step=mod/d;
        for(int v=l+rem2(-x/d-l,step);v<=h;v+=step){
            u[i]=v;self(self,i-1,all);
        }
    };
    rec(rec,13,false);rec(rec,13,true);
    cout<<"special "<<id<<" tuples "<<count<<" lifts "<<left<<endl;
    assert(count==3872&&left==(id==1145?12250:id==1147?9000:id==1149?10120:11000));
}
set<F> seen;
void test(int id,Basis W){
    auto U=images(W);
    Lists L(W);
    int a=0,c=0;
    for(auto v:L.all){
        int E=0;
        for(int i=1;i<8;i++)if(v[i])E|=1<<i;
        if(!diag[E].test(U,v))continue;
        ++a;
        seen.insert(v);
        bool ok=false;
        for(auto y:minima)if(dominates(v,y))ok=true;
        if(!ok){
            ++c;
            assert(dominates(v,special)&&(id>=1145&&id<=1151));
        }
    }
    if(c)low(id,W);
    cout<<id<<" "<<L.all.size()<<" "<<a<<" "<<c<<endl;
}
void check(){
    prepare();setup();C.init();
    auto O=orders(2);
    map<Basis,vector<Basis>> S;
    for(auto& A:O)S[orbit_order(A)].push_back(A);
    assert(O.size()==1781&&S.size()==1433);
    for(int id:ids){
        auto& [W,V]=*next(S.begin(),id-1);
        assert(V.size()==1&&V[0]==W);
        test(id,W);
    }
    assert(seen.size()==51);cout<<"Total spectra "<<seen.size()<<endl;
}
}
#ifndef OCTMULTITOP_INCLUDE
int main(){top120::check();}
#endif
