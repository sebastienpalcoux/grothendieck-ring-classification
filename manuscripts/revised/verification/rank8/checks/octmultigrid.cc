// Special coordinates at q=32 in Q(sqrt(2),sqrt(3),sqrt(5)).
// Compile with C++17, run beside octmultinext.txt, assertions enabled.
#define OCTMULTIUNITS_INCLUDE
#include "octmultiunits.cc"
#define OCTMULTINEXT_INCLUDE
#include "octmultinext.cc"
namespace grid120 {
using namespace next120;
using Grid=array<vector<Cut>,21>;
ll bound(const Pair& X,const Grid& A){
    ll b=0;
    for(int i=0;i<7;i++){
        ll z[3]={-3*S,-3*S,-3*S};
        for(int k=0;k<3;k++)for(auto& c:A[3*i+k])z[k]=max(z[k],lower(c,X));
        z[0]=max(z[0],S/196);
        if(z[1]+z[2]>0)return -1;
        ll u=-min(z[1],z[2]);assert(u<=3*S);
        b+=(u*u+z[0]-1)/z[0];
    }
    return b;
}
void test(){
    Grid dense;
    for(int i=0;i<7;i++)for(int k=0;k<3;k++){
        Coeff A{},B{};
        if(!k)A[i]=S;else B[i]=k==1?S:-S;
        for(int x=0;x<10;x++)for(int y=0;y<10;y++)for(int h=0;h<10;h++)
            dense[3*i+k].emplace_back(x*S/2,y*S/2,0,h*S/2,A,B);
    }
    auto even=[](const Cut& c){
        for(int i:{0,1,3,4,5}){
            auto r=c.ray[i];assert(r[0]==r[1]&&r[2]==r[3]);
        }
    };
    for(auto& c:line)even(c);
    for(auto Z:{&dense,&mixed})for(auto& A:*Z)for(auto& c:A)even(c);
    int raw=0,kept=0,extra=0;ll least=2000;
    for(int r=-8;r<16;r++)for(int v=max(2*r,-4*r)-16;v<=16;v++)
    for(int x=-16;x<=16;x++)for(int y=abs(x)-16;y<=16-abs(x);y++){
        raw++;
        Pair X{};
        X[2]=x;X[6]=r;X[9]=y;X[13]=v;
        ll a=0;bool pass=true;
        for(auto& c:line){
            ll u=lower(c,X);
            if(7*u>c.t+7)pass=false;
            if(c.t){assert(c.t==S);a=max(a,u);}
        }
        if(!pass)continue;
        kept++;
        ll l=a/10000-1;assert(l>=944&&7*l<10000);
        least=min(least,l);
        ll m=2*S+5*l*10000+isqrt(24*l*(10000-l)*S)-2;
        if(bound(X,mixed)<m)continue;
        extra++;
        assert(bound(X,dense)<m);
    }
    assert(raw==222360&&kept==26641&&extra==56&&least==944);
    cout<<"tuples "<<raw<<" linear "<<kept<<" extra "<<extra<<" least "<<least<<endl;
}
}
#ifndef OCTMULTIGRID_INCLUDE
int main(){prepare();next120::cuts("octmultinext.txt");grid120::test();}
#endif
