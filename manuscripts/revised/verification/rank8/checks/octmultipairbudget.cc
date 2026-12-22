// Conductor 120, two balanced half masses at eight and twenty-four.
// Read the split projections and signed lifts from octmultipairtrace.
#define OCTMULTIPAIRTRANSPORT_INCLUDE
#include "octmultipairtransport.cc"

namespace pairbudget120 {
using namespace transport120;
using pairbalanced120::Profile;
void mesh8(const Basis&E) {
    F u=basis[3]-3*::x,t=prod(u,basis[2]-2*::one);
    int a=32,b=32;
    for(auto z:E) {
        a=gcd(a,pairing(u,z));b=gcd(b,pairing(t,z));
    }
    assert(a==8&&b==8);
}
void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream src(argv[2],ios::binary),flags(argv[3],ios::binary);
    assert(src&&flags);
    Clip c;Signed a;
    set<int> lattices;
    map<Profile,int> stats;
    int n=0;
    while(a.read(src)){
        ++n;assert(flags.get()==64);
        auto&r=L.at(a.pos-1);
        if(pairmask(r)!=3)continue;
        for(const auto& z:local_row(column(r,a)))assert((z-four120::Z{1}).div(2));
        assert(!a.xy[2]&&!a.xy[8]&&!a.xy[4]&&!a.xy[10]);
        Profile p{};
        int j=0;
        for(int k:{12,13,8,9}){
            assert(r.p[k]%2048==0);
            p[j++]=r.p[k]/2048;
        }
        int e=c.tighten(r,a,other_label(3));
        auto&W=c.E[e];
        if(lattices.insert(e).second){
            assert(section120::Check(W).allowed==200);
            mesh8(W);
        }
        Grid G(3,r,O.at(r.id),W);
        half(G,matrix(r,a));
        ++stats[p];
    }
    assert(n==672&&src.eof()&&flags.get()==-1);
    for(auto&[p,t]:stats)
        cout<<"Profile "<<p[0]<<" "<<p[1]<<" "<<p[2]<<" "<<p[3]<<" "<<t<<endl;
    cout<<"Lattices "<<lattices.size()<<endl;
}
}
#ifndef OCTMULTIPAIRBUDGET_INCLUDE
int main(int argc,char**argv){assert(argc==4);pairbudget120::run(argv);}
#endif
