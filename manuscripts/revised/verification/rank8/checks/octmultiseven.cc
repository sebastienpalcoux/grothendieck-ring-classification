// The center dimension sum at q=128 for Q(sqrt(2),sqrt(3),sqrt(5)).
// c++ -std=c++17 -O3 octmultiseven.cc -o octmultiseven
#define OCTMULTIUNITS_INCLUDE
#include "octmultiunits.cc"

namespace seven120 {
using namespace global120;
constexpr int q=128;
Lattice order(F b){
    assert(residue(b,2)==one);
    Lattice L(q);
    F z=power(b,6*q-1,q);
    assert(mul(b,z,q)==one);
    for(int g=0;g<8;g++)L.add(mul(act(g,b),z,q));
    bool change=true;
    while(change){
        change=false;
        for(F a:Basis(L.a))for(F c:Basis(L.a))
            change|=L.add(mul(a,c,q));
    }
    assert(L.length()==28);
    for(F a:L.a)for(int k=1;k<8;k++)assert(a[k]%4==0);
    return L;
}
set<F> projective(const Lattice& L){
    set<F> V={one};
    for(F a:L.a){
        a[0]=0;
        auto old=V;
        for(F w:old){
            F x=w;
            do{
                V.insert(x);
                x=residue(x+a,16);
            }while(x!=w);
        }
    }
    return V;
}
set<F> classes_in_order(const Lattice& L,const set<F>& H){
    auto P=projective(L);
    set<F> out;
    for(int mask=0;mask<512;mask++){
        F u=one;
        for(int i=2;i<11;i++)if(mask>>(i-2)&1)u=mul(u,generators[i],16);
        F w=power(u,33,16);
        F z=power(w,95,16);
        assert(mul(w,z,16)==one);
        for(F a:P)if(H.count(normal(mul(a,z,16),16))){
            assert(mask==0);
            out.insert(a);
        }
    }
    cout<<" projective "<<P.size()<<" matches "<<out.size();
    return out;
}
void pairs(const Lattice& L){
    // Twice T(sqrt(rad[i])*a) is rad[i]*radical(a)[i].
    for(int i=1;i<8;i++)for(int j=i+1;j<8;j++){
        Rows<2> V;
        for(F a:L.a)for(int g=0;g<8;g++){
            F y=radical(act(g,a));
            int u=rad[i]*y[i],v=rad[j]*y[j];
            assert(u%2==0&&v%2==0);
            V.push_back({u/2,v/2});
        }
        auto E=echelon(V,512);
        for(Row<2> y:{Row<2>{32,0},Row<2>{0,32}}){
            for(int k=0;k<2;k++){
                int a=rem2(y[k],512),b=E[k][k];
                assert(a%b==0);
                for(int l=k;l<2;l++)y[l]-=a/b*E[k][l];
            }
        }
    }
}
void verify(){
    auto all=classes(16);
    auto V=reduce(all[0],Data(0,16));
    for(int m:{32,64,128})V=lift(V,Data(0,m));
    assert(V.size()==8);
    auto H=units(16);
    set<Basis> orders;
    int n=0;
    for(auto b:V){
        auto L=order(b);
        orders.insert(L.a);
        cout<<"span "<<++n;
        auto P=classes_in_order(L,H);
        assert(P.size()==16);
        pairs(L);
        cout<<" pairs 21"<<endl;
    }
    assert(orders.size()==8);
}
}
#ifndef OCTMULTISEVEN_INCLUDE
int main(){
    prepare();
    seven120::verify();
}
#endif
