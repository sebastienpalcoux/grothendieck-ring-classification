// Check the integral option for the last 108 lifts of the pair (2,3).
// C++17 with assertions. Input: projection catalog and signed records
// with flags from octmultipairhigh. The remaining option has half entries.
#define OCTMULTIPAIRHIGH_INCLUDE
#include "octmultipairhigh.cc"
namespace pairweak120 {
using namespace twoshift120;
void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream src(argv[2],ios::binary),bits(argv[3],ios::binary);
    assert(src&&bits);
    Signed a;pairhigh120::Solver S(O);
    map<int,CheckShift> R;
    int n=0,m=0,k=0;
    set<int> pos,orders;
    while(a.read(src)){
        ++n;assert(bits.get()==64);
        auto&r=L.at(a.pos-1);assert(pairmask(r)==3);
        if(pairhigh120::strong(r))continue;
        ++m;pos.insert(a.pos);orders.insert(r.id);
        S.solve(r,a,[](auto&...){return true;});
        int e=S.c.tighten(r,a,other_label(3));
        F y{a.pos,e};auto&G=S.T.at(y);
        auto K=matrix(r,a);auto x=column(r,a);
        auto&Q=R.try_emplace(e,S.I.at(e)).first->second;
        liftpair120::Table T(G.system(K),K,2,3,r,a);
        for(auto&[p,q]:S.used.at(y).at(Indices(G,K,a)).opts){
            if(p[0].first[2]!=4)continue;
            if(!Q.B.possible(p,q,Q.B.list({{},x})))continue;
            if(!T.match(p,q,[](const auto&,const auto&){return true;}))continue;
            assert(p.size()==1&&q.size()==1);
            Q.test(p[0],q[0],x);++k;
        }
    }
    assert(n==144&&m==108&&src.eof()&&bits.get()==-1);
    assert(k==S.shorter);
    int t=0;for(auto&[e,Q]:R)t+=int(Q.tested.size());
    cout<<"Lifts "<<m<<" "<<pos.size()<<" "<<orders.size()<<endl;
    cout<<"Options "<<k<<" "<<S.single<<" "<<S.both<<" "<<t<<endl;
}
}
#ifndef OCTMULTIPAIRWEAK_INCLUDE
int main(int argc,char**argv){assert(argc==4);pairweak120::run(argv);}
#endif
