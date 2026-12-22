// Conductor sixty, class 1791. Same input as oct60energy.cc.
#define OCT60_ENERGY_EXTRA
#include "oct60energy.cc"

namespace top1791 {
using namespace gg;
using Triple=Vec<3>;
// If S is the span, 8m is integral and annihilates S modulo 64.
struct Sample {
    transfer::Span<3,128> S;
    void add(F a,int factor){
        auto u=low::split(a-expand(a,G[1]));
        for(int i=0;i<8;i++){
            Triple r{};
            for(int j=0;j<3;j++)r[j]=factor*u[j][i];
            S.member(r,true);
        }
    }
    void init(const Basis&H,const wjoint::Vacuum&v){
        for(auto b:H)for(auto&g:G)add(expand(b,g),2);
        for(int k=0;k<256;k++){
            F b{};
            for(int i=0;i<8;i++)if((k>>i)&1)b=b+H[i];
            F t=b*b;
            bool divisible=true;
            for(int&x:t){if(x%4)divisible=false;x/=4;}
            if(divisible&&contains(H,t))for(auto&g:G)add(expand(b,g),1);
        }
        for(int i=0;i<3;i++){
            Triple f{};f[i]=64;assert(S.member(f));
        }
        for(auto q:v.q){
            // At sigma and theta, q is only determined up to odd scaling.
            F t=expand(q,G[2])*expand(q,G[4])-q*expand(q,G[6]);
            assert(gain::reduce(t,8)==4*one);
        }
    }
    bool accepts(Triple m)const{
        for(auto&v:S.b)
            if((v[0]*m[0]+v[1]*m[1]+v[2]*m[2])%64)return false;
        return true;
    }
};
struct Summary {
    map<int,Sample> tests;
    map<Triple,int> tab;
    set<int> small;
    int n=0,left=0,high=0;
    bool test(int j,const Basis&H,const Z&z,const wjoint::Vacuum&v){
        ++n;
        if(!tests.count(j))tests[j].init(H,v);
        auto& T0=tests.at(j);
        Triple h{},b{};
        for(int i=0;i<3;i++){
            int u=z[T+2+i];
            b[i]=u+z[N+2+i];h[i]=P-u-b[i];
            assert(b[i]>=0&&h[i]>=0);
        }
        if(h==Triple{}){
            assert(b!=Triple{});
            small.insert(j);++left;return true;
        }
        bool present=false;
        for(int x=0;x*P<=8*h[0];x++)
         for(int y=0;y*P<=8*h[1];y++)
          for(int t=0;t*P<=8*h[2];t++){
            Triple l={x,y,t};
            if(l==Triple{}||!T0.accepts(l))continue;
            ++tab[l];present=true;
            assert(!(y&&(x||t)));
            assert((x+2*y+t)%8!=0);
          }
        high+=present;
        return false;
    }
    void summary(){
        assert(n==6536&&tests.size()==46);
        cout<<"Eighth roots "<<left<<" orders "<<small.size()
            <<" higher before the character test "<<high<<endl;
        for(auto [row,c]:tab)cout<<row[0]<<" "<<row[1]<<" "<<row[2]<<" "<<c<<endl;
    }
};
template<class Action>void run(Action action){
    Summary S;
    energy1791::run([&](int j,const Basis&H,const Z&z,int mask,
                 transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p){
        if(S.test(j,H,z,v))action(j,H,z,mask,e,v,p);
    });
    S.summary();
}
}
#ifndef OCT60_TOP_EXTRA
int main(){
    wide::init();
    energy1791::read();
    top1791::run([](auto&&...){});
}
#endif
