// Class 1670, q=32p. The numbering is internal to this square class.
#include "oct60scan.hpp"
namespace seven60 {
using namespace gg;
bool zero(F a,int d){
    for(int t:a)if(rem(t,d))return false;
    return true;
}
struct Test {
    int num=0,missing=0;
    ll accepted=0,partial=0;
    Test(const Basis& A){
        F q=::U.at(1670);
        while(residue(q)!=one)q=q*generator;
        auto lift=[&](auto& self,F a,int n)->void{
            if(!test(A,a,2<<n))return;
            if(n<4){
                for(F v:lifts[n])self(self,a*v,n+1);
                return;
            }
            F inv=inverse(a);
            for(auto& g:G)if(!contains(A,expand(a,g)*inv))return;
            num++;
            F b=a+expand(a,G[1]),c=a-expand(a,G[1]);
            F B=b+expand(b,G[4]),C=c+expand(c,G[4]);
            assert(!zero(b+expand(b,G[2]),32)); // no fixed pair at 15
            assert(!zero(B-expand(B,G[2]),32)); // 5
            assert(!zero(b-expand(b,G[4]),16)); // 15
            assert(!zero(C-expand(C,G[2]),32)); // 60
            if(zero(C+expand(C,G[2]),32))missing|=1;
            if(zero(c-expand(c,G[4]),16))missing|=2;
        };
        lift(lift,q,1);
        assert(num);
    }
    bool projected(const Z& z)const{
        if(z[R]==P || !z[T+4])return false;
        for(int i=0;i<2;i++)if(!z[T+i]&&!z[R+i])return false;
        for(int i=0;i<2;i++)if(!(missing>>i&1)&&!z[T+2+i])return false;
        return true;
    }
    void operator()(const Basis&,const Regular&,const Z& z,array<ll,12>&){
        if(!projected(z))return;
        accepted++;
        if(2*z[T]-z[V]<P||2*z[T+1]-z[V+1]<P)partial++;
    }
};
void init(){
    for(int i=0;i<7;i++)for(int&v:fu[i])cin>>v;
    for(int i=0;i<10;i++){int j;cin>>j;for(int&v : ::U[j])cin>>v;}
    assert(cin&&::U.size()==10);
    setup();solve(1670,0,1);
    inputs();field();setupstable();
}
}
#ifndef OCT60_SEVEN_EXTRA
int main(){
    seven60::init();
    int j=0;
    for(auto&[A,S]:orders)if(index2(A)==16){
        seven60::Test t(A);
        auto n=oct60scan::run(A,t);
        if(n[0])cout<<j<<" "<<t.num<<" "<<t.missing<<" "<<n[0]<<" "<<n[1]
           <<" "<<n[5]<<" "<<n[6]<<" "<<t.accepted<<" "<<t.partial<<endl;
        j++;
    }
    assert(j==73);
}
#endif
