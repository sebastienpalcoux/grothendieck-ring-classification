// Joint dyadic and odd-prime tests at q=128 in Q(sqrt(2),sqrt(3),sqrt(5)).
// c++ -std=c++17 -O3 octmultianti.cc -o octmultianti
#define OCTMULTIUNITS_INCLUDE
#include "octmultiunits.cc"

namespace anti120 {
using namespace global120;
constexpr int q=16;

set<F> targets(int j,const set<F>& initial){
    Data d(j,q);
    auto V=reduce(initial,d);
    for(int m=2*q;m<=128;m*=2)V=lift(V,Data(j,m));
    set<Basis> spans;
    for(auto w:V)spans.insert(d.key(residue(w,q)));
    set<F> W;
    for(auto w:initial)if(spans.count(d.key(w)))W.insert(w);
    cout<<"j "<<j<<" spans at 128 "<<V.size()<<" spans at 16 "<<spans.size()
        <<" residues at 16 "<<W.size()<<endl;

    set<F> H={one};
    for(int i=4;i<11;i++){
        F v=normal(power(generators[i],24,q),q);
        while(!H.count(v)){
            auto old=H;
            for(F a:old)H.insert(normal(mul(a,v,q),q));
            v=normal(mul(v,v,q),q);
        }
    }
    assert(H.size()==16);
    set<F> expanded;
    for(auto w:W)for(auto v:H)expanded.insert(normal(mul(w,v,q),q));
    return expanded;
}

F mododd(F a,int p){
    for(int& v:a)v=(v%p+p)%p;
    return a;
}
F powodd(F a,int n,int p){
    F w=one;
    for(;n;n/=2,a=mododd(prod(a,a),p))
        if(n%2)w=mododd(prod(w,a),p);
    return w;
}
// Antisymmetries of the 2-primary projection at an odd prime.
int negative(int p,int j,int mask,const array<int,7>& a){
    int r=p==3?2:3;
    F z=powodd(rho,j,p);
    for(int i=0;i<11;i++)if(i!=r&&(mask>>i&1))z=mododd(prod(z,generators[i]),p);
    for(int i=0;i<7;i++)z=mododd(prod(z,powodd(generators[i+4],6*a[i],p)),p);
    z=powodd(z,p==3?3:15,p);
    int m=0;
    for(int g=0;g<8;g++){
        int s=(mask>>r&1)?sign(g,p==3?1:4):1;
        if(mododd(s*act(g,z)+z,p)==F{})m|=1<<g;
    }
    return m;
}
void verify(){
    auto initial=classes(q);
    int sig[11];
    for(int i=0;i<11;i++)sig[i]=signature(generators[i]);
    array<array<F,4>,7> v;
    for(int i=0;i<7;i++)for(int a=0;a<4;a++)
        v[i][a]=power(generators[4+i],6*a,q);
    for(int j:{0,2}){
        auto W=targets(j,initial[j]);
        int raw=0,at3=0,both=0;
        for(int mask=0;mask<2048;mask++)if(!(mask&2)){
            F u=one;
            int s=0;
            for(int i=0;i<11;i++)if(mask>>i&1){
                s^=sig[i];
                u=mul(u,generators[i],q);
            }
            if(s)continue;
            F b=power(u,33,q);
            for(int code=0;code<16384;code++){
                F w=b;
                array<int,7> a;
                for(int i=0;i<7;i++){
                    a[i]=code>>(2*i)&3;
                    w=mul(w,v[i][a[i]],q);
                }
                if(!W.count(normal(w,q)))continue;
                raw++;
                int m3=negative(3,j,mask,a);
                if(!m3)continue;
                at3++;
                int m5=negative(5,j,mask,a);
                if(!m5)continue;
                both++;
                assert(j==0&&mask==0);
                assert(m3==204&&m5==102);
                for(int i=0;i<7;i++)assert(a[i]%2==(i==2||i==6));
                assert((a[3]+a[4])%4==2&&a[5]==2);
            }
        }
        cout<<"dyadic "<<raw<<" with 3 "<<at3<<" with 3 and 5 "<<both<<endl;
        assert(both==(j==0?32:0));
    }
}
}
#ifndef OCTMULTIANTI_INCLUDE
int main(){
    prepare();
    anti120::verify();
}
#endif
