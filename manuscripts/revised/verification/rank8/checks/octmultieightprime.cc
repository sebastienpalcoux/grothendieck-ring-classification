// Leading characters at five for row five at (8,24).
// C++17 with assertions. Input is the j=2 file of octmultisparse.
#define OCTMULTIEIGHTANGLE_INCLUDE
#include "octmultieightangle.cc"
namespace short120 {
using OddKey=array<int,4>; // row, projective space, unit mask, leading character
struct Prime24:At24 {
    using At24::At24;
    set<pair<int,Basis>> marked;
    set<OddKey> leading;
    void active(int n,const Assignment&s,const LowRecord&)override{
        if(n!=5)return;
        if(marked.emplace(n,s.E).second){
            Basis E=s.E;for(auto&x:E)x=2*x;
            auto&C=six120::C;
            for(int h:{60,255})for(auto p:units(E,h)){
                if(h==60&&p->sg!=4)continue;
                F z=normal(residue(divide(divide(p->val)),16),16);
                bool found=false;
                for(int t:C.coarse[pack3(z)]){
                    auto&c=C.masks[t];
                    auto key=pack4(normal(mul(z,c.inv,16),16));
                    auto it=C.H.find(key);if(it==C.H.end())continue;
                    for(auto&pr:it->second){
                        found=true;
                        // Remove the radical sqrt(5), then restore its sign.
                        F v=mododd(prod(prod(pr.second,c.b),powodd(rho,30,5)),5);
                        int i=0;while(i<8&&(radical(v)[i]%5==0))++i;
                        assert(i<8);
                        int j=eta[i]^((t&2)?4:0);
                        for(int g=0;g<8;g++)
                            assert(mododd(sign(j,g)*v-((t&2)?sign(4,g):1)*act(g,v),5)==F{});
                        leading.insert({n,h,t,j});
                    }
                }
                assert(found);
            }
        }
    }
    void counts599(){
        counts();
        for(auto [n,h,t,j]:leading)
            cout<<"Prime "<<n<<" "<<h<<" "<<t<<" "<<j<<endl;
    }
};
}
#ifndef OCTMULTIEIGHTPRIME_INCLUDE
int main(int n,char**c){
    assert(n==2);
    low120::init();short120::setup_short();
    ifstream in(c[1]),f("octmultiregular.txt");assert(in&&f);
    reg120::Reduction B(f);
    short120::Prime24 h(B);h.run(in);h.counts599();
}
#endif
