// Odd Weyl projection of the two primitive columns.
// C++17, assertions enabled. Projection catalog and signed records with
// flags from octmultipairtworanks, then two filtered output files.
#define OCTMULTIPAIRTRANSPORT_INCLUDE
#include "octmultipairtransport.cc"

namespace pairtrace120 {
using namespace transport120;
using saturate120::Grid;
using saturate120::System;

void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream src(argv[2],ios::binary),bits(argv[3],ios::binary);
    ofstream dst(argv[4],ios::binary),flags(argv[5],ios::binary);
    assert(src&&bits&&dst&&flags);
    Clip c;Signed a;
    set<int> pos,orders;set<Basis> lattices;
    map<pair<int,int>,array<int,2>> tally;
    int n=0,m=0;
    while(a.read(src)){
        int b=bits.get();
        assert(b==64);++n;
        auto&r=L.at(a.pos-1);
        int h=pairmask(r);assert(h==9||h==3);
        bool cut=false;
        if(h==9&&!a.xy[11]){
            int e=c.tighten(r,a,other_label(h));
            Grid G(h,r,O.at(r.id),c.E[e]);
            auto B=G.system(matrix(r,a));
            System::Row t{};
            t[G.k+7]=t[G.l+7]=System::m/64;
            cut=!B.T.add(t);
        }
        tally[{h,abs(a.xy[11])}][int(cut)]++;
        if(cut)continue;
        pos.insert(a.pos);orders.insert(r.id);lattices.insert(r.E);
        ++m;a.write(dst);flags.put(char(b));
    }
    dst.close();flags.close();
    assert(n==966&&src.eof()&&bits.get()==-1&&dst&&flags);
    for(const auto&[h,v]:tally)
        cout<<"Pair "<<h.first<<" "<<h.second<<" "<<v[0]<<" "<<v[1]<<endl;
    cout<<"Projection "<<m<<" "<<pos.size()<<" "<<orders.size()<<" "<<lattices.size()<<endl;
}
}
#ifndef OCTMULTIPAIRTRACE_INCLUDE
int main(int argc,char**argv){assert(argc==6);pairtrace120::run(argv);}
#endif
