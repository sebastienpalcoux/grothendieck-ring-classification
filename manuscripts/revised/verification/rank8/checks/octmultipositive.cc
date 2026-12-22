// Sign obstruction at q=16 and 32. C++17 with assertions.
#define OCTMULTIFIVECASE_INCLUDE
#include "octmultifivecase.cc"
namespace pos120 {
using namespace four120;
int test(int e,int j,const Basis& B){
    const int q=1<<e;
    Eql H(m0);
    auto eq=[&](F b,int c,int mod){
        int k=m0/mod;
        RowU<33> v{};
        F z=trace_form(residue(b,mod));
        for(int i=0;i<8;i++)v[i+16]=k*dot(prod(basis[i],j?prod(rho,rho):one),z);
        v[32]=k*c;
        H.add(v);
    };
    eq(one,-q,2*q);
    for(auto b:B){
        eq(b,0,q);
        for(int g=1;g<8;g++)eq(act(g,b)-b,0,2*q);
    }
    for(int l=0;l<2;l++){
        RowU<33> v{};
        for(int i=0;i<4;i++)v[i+16+4*l]=m0/2;
        v[32]=(1-l)*m0/2;
        H.add(v);
    }
    if(H.A[32][32]!=m0)return 0;
    Odd X(e,j,B);
    if(X.Z.empty())return 1;
    auto V=X.H;
    for(auto b:B)for(int g=1;g<8;g++)
        X.eq(V,{},{},trace_form(residue(act(g,b)-b,2*q)),0,m0/(2*q));
    return X.ok(V)?3:2;
}
void last(const Basis& B){
    using namespace six120;
    constexpr int Dm=109,q=32;
    Solver<Dm> A,R;
    auto W=orbit_order(B);
    for(auto& a:W)a=2*a; // kernel uses 64 as its modulus
    A.exact(Slice(kernel(W,255),0,false),0,0,true);
    assert(A.hits==64);
    for(auto s:supports())R.rows(s,kernel(W,s.mask),0);
    for(auto w:R.B.B){
        for(auto& t:w)t*=2;
        A.B.solve(w,true);
    }
    for(int i=0;i<Dm;i++){
        Moment<Dm> w{};w[i]=16*q*q;A.B.solve(w,true);
    }
    assert(!A.B.solve(A.ref,false));
    cout<<"doubled moments "<<A.hits<<" "<<Dm<<endl;
}
void run(){
    const int e=5;
    prepare();
    six120::C.init();six120::powers.init();six120::cosets.init();
    for(int j:{0,2}){
        auto V=basefour::orders(e,j);
        array<int,4> n{};
        for(auto& B:V){
            int r=test(e,j,B);
            n[r]++;
            if(r==3){assert(!j);last(B);}
        }
        array<int,4> a={6056,210,217,1},b={6645,207,566,0};
        assert(n==(j?b:a));
        cout<<"orders "<<j<<" "<<V.size();
        for(auto c:n)cout<<" "<<c;
        cout<<endl;
    }
}
}

namespace pos120 {
// At q=16 compare C w(b) with S w(b) on the self-dual positions.
int vacuum(const Basis& B,Odd& L,const Spec& a){
    constexpr int q=16;
    Eql W=L.H;
    L.add(W,a);
    for(auto b:B)for(int g=1;g<8;g++)
        L.eq(W,{},{},trace_form(residue(act(g,b)-b,2*q)),0,m0/(2*q));
    if(!L.ok(W))return 0;
    static auto M=maps8();
    for(auto b:B)for(int g=0;g<8;g++)for(int l=0;l<2;l++){
        F u=residue(act(g,b),2*q);
        F f=trace_form(u),v{};
        for(int i=0;i<8;i++)v=v+u[i]*M[l][i];
        int z=q*v[7];
        for(int i=0;i<7;i++){
            assert(a[off+X12+i]%(D/q)==0);
            z+=v[i]*(a[off+X12+i]/(D/q));
        }
        assert(z%8==0);
        if(!l)L.eq(W,{},{},f,-z/8,m0/(2*q));
        else if(z/8%(2*q))return 1;
    }
    return L.ok(W)?3:2;
}
void sixteen(){
    next120::cuts("octmultinext.txt");
    Coarse c(4,0);
    fivecase::Filter F;
    array<int,4> n{},s{};
    for(auto& B:c.O){
        int r=test(4,0,B);
        n[r]++;
        if(r!=3)continue;
        auto z=c.search(B);
        if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            if(F.pass(L,a).empty())continue;
            int t=vacuum(B,L,a);
            s[t]++;
            if(t==3){
                int active=0;
                for(int k=2;k<6;k++)active+=a[off+A12+2*k+1]!=0;
                assert(active==1);
            }
        }
    }
    const array<int,4> u={4434,118,432,53},v={10,10,91,24};
    assert(n==u&&s==v);
    cout<<"orders 16";for(int k:n)cout<<" "<<k;
    cout<<" vacuum";for(int k:s)cout<<" "<<k;
    cout<<endl;
}
}
int main(){
    pos120::run();
    pos120::sixteen();
}
