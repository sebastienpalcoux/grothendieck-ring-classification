// Global classes and upper precision bound for Q(sqrt(2),sqrt(3),sqrt(5)).
// c++ -std=c++17 -O3 octmultiunits.cc -o octmultiunits
#define main octmultibase_main
#include "octmultibase.cc"
#undef main

namespace global120 {
constexpr array<F,11> generators={{
   {-1}, {1,-4,0,1}, {-2,0,1}, {1,0,0,0,-2},
   {1,0,0,0,-1}, {0,-4,0,1}, {1,3,0,-1}, {1,-4,0,1,0,4,0,-1},
   {-1,0,0,0,0,1}, {-1,3,0,-1,1}, {-2,3,1,-1}
}};
constexpr F rho=generators[1];
using Classes=array<set<F>,3>;
int signature(F a){
    // In the radical basis each square root is enclosed to 1/10^6.
    F v=radical(a);
    int mask=0;
    for(int g=0;g<8;g++){
        ll n=0,err=0;
        for(int i=0;i<8;i++){
            n+=ll(v[i])*sign(g,eta[i])*isqrt(ll(rad[i])*1000000000000);
            err+=abs(v[i]);
        }
        assert(abs(n)>err);
        if(n<0)mask|=1<<g;
    }
    return mask;
}
void verify_generators(){
    int norm[]={1,4,81,625,1,1,1,1,1,1,1};
    for(int i=0;i<11;i++){
        F n=one;
        for(int g=0;g<8;g++)n=prod(n,act(g,generators[i]));
        assert(n==norm[i]*one);
    }
    int primes[][3]={{71,20,9},{71,20,63},{71,32,9},{71,32,63},
                    {71,39,9},{71,39,63},{191,13,89},{241,96,52}};
    set<int> masks={0};
    for(auto& row:primes){
        int p=row[0],x=row[1],f=row[2];
        for(int j=2;j*j<=p;j++)assert(p%j);
        assert((x*x*x*x-4*x*x+1)%p==0&&(f*f-f-1)%p==0);
        int mask=0;
        for(int i=0;i<8;i++){
            F u=generators[i?i+3:0];
            int v=0;
            for(int k=3;k>=0;k--)v=(x*v+u[k]+f*u[4+k])%p;
            int w=1;
            for(int k=1;k<p;k+=2)w=w*(v+p)%p;
            assert(w==1||w==p-1);
            if(w!=1)mask|=1<<i;
        }
        auto previous=masks;
        for(int h:previous)masks.insert(h^mask);
    }
    assert(masks.size()==256);
}
F normal(F w,int q){
    for(int x:w)if(x%2)return residue(invodd(x,q)*w,q);
    assert(false);return {};
}
Basis rho_ratios(int j,int q){
    Basis U;
    F unit=half(power(rho,4,2*q));
    F inverse=power(unit,6*q-1,q);
    assert(mul(inverse,unit,q)==one);
    for(int g=0;g<8;g++){
        F n=mul(power(act(g,rho),j,2*q),power(rho,4-j,2*q),2*q);
        U[g]=mul(half(n),inverse,q);
        assert(valuation(U[g]-one)>0);
    }
    return U;
}
struct Data {
    int j,q;
    F factor;
    Basis ratios;
    Data(int j,int q):j(j),q(q),factor(power(rho,j,q)),ratios(rho_ratios(j,q)){}
    Basis translates(F w)const{
        Basis T;
        for(int g=0;g<8;g++)T[g]=mul(residue(act(g,w),q),ratios[g],q);
        return T;
    }
    bool moments(F w)const{
        F b=mul(w,factor,q);
        if(tr(b)%q)return false;
        F inv=power(w,6*q-1,q);
        auto V=translates(w);
        for(int g=1;g<8;g++){
            F h=mul(V[g],inv,q);
            for(int l=g;l<8;l++)if(pairing(h,residue(act(l,b),q))%q)return false;
        }
        return true;
    }
    Basis key(F w)const{
        Lattice L(q);
        for(F a:translates(w))L.add(a);
        return L.a;
    }
};
set<F> units(int q){
    set<F> H={one};
    for(int i=4;i<11;i++){
        F v=normal(power(generators[i],6,q),q);
        while(!H.count(v)){
            auto old=H;
            for(F a:old)H.insert(normal(mul(a,v,q),q));
            v=normal(mul(v,v,q),q);
        }
    }
    return H;
}
Classes classes(int q){
    assert(q==8||q==16);
    verify_generators();
    int sig[11];for(int k=0;k<11;k++)sig[k]=signature(generators[k]);
    auto H=units(q);
    Classes W;
    int total=0;
    for(int mask=0;mask<2048;mask++){
        int s=0;F u=one;
        for(int i=0;i<11;i++)if(mask>>i&1){
            s^=sig[i];
            if(i!=1)u=mul(u,generators[i],q);
        }
        if(s)continue;
        assert(!(mask&2));
        F v=power(u,33,q);
        assert(valuation(v-one)>0);
        for(int j:{0,2}){
            total++;
            Data d(j,q);
            for(F a:H){
                F w=normal(mul(v,a,q),q);
                if(d.moments(w))W[j].insert(w);
            }
        }
    }
    assert(total==32);
    cout<<"q "<<q<<" unit subgroup "<<H.size()<<endl;
    return W;
}
vector<F> reduce(const set<F>& W,Data d){
    set<Basis> keys;
    vector<F> out;
    for(F w:W)if(keys.insert(d.key(w)).second)out.push_back(w);
    return out;
}
vector<F> lift(const vector<F>& W,Data d){
    set<Basis> keys;
    vector<F> out;
    for(F w:W){
        int i=0;while(w[i]%2==0)i++;
        assert(w[i]==1);
        for(int mask=0;mask<256;mask++)if(!(mask>>i&1)){
            F u=w;
            for(int k=0;k<8;k++)if(mask>>k&1)u[k]+=d.q/2;
            if(d.moments(u)&&keys.insert(d.key(u)).second)out.push_back(u);
        }
    }
    return out;
}
void verify(){
    for(int q:{8,16}){
        auto W=classes(q);
        for(int j:{0,2}){
            auto V=reduce(W[j],Data(j,q));
            cout<<"j "<<j<<" projective "<<W[j].size()<<" spans "<<V.size();
            if(q==16){
                for(int n=32;n<=256;n*=2){
                    V=lift(V,Data(j,n));
                    cout<<" "<<V.size();
                }
                assert(V.empty());
            }
            cout<<endl;
        }
    }
}
}
#ifndef OCTMULTIUNITS_INCLUDE
int main(){
    prepare();
    global120::verify();
}
#endif
