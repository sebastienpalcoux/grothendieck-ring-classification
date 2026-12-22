// Reduction of the local vacuum column on dyadic twist one.
// C++17, assertions enabled. Read the catalog and signed records
// of octmultipairtransport. The list is unchanged at this step.
#define OCTMULTIPAIRTRANSPORT_INCLUDE
#include "octmultipairtransport.cc"

namespace pairdefects120 {
using namespace transport120;
using saturate120::Grid;
using saturate120::System;
void run(const char* catalog_path,const char* signed_path){
    pairsieve120::init();
    auto L=catalog(catalog_path);auto O=basefour::orders(5,0);
    ifstream f(signed_path,ios::binary);
    assert(f);
    Clip c;Signed a;
    int n=0,count=0,unequal=0;
    while(a.read(f)){
        ++n;
        auto&r=L.at(a.pos-1);
        if(pairmask(r)!=9)continue;
        ++count;
        if(!a.xy[11])continue;
        ++unequal;
        assert(abs(a.xy[11])==8);
        int e=c.tighten(r,a,other_label(9));
        Grid G(9,r,O.at(r.id),c.E[e]);
        auto A=G.system(matrix(r,a));
        System::Row t{};
        for(int i=0;i<7;i++)for(int k=0;k<4;k++)
           t[i]+=U(D0[k][i])*(System::m/16);
        assert(!A.T.add(t));
    }
    assert(n==8314&&f.eof());
    cout<<"Pair 2,7 "<<count<<" unequal "<<unequal<<endl;
}
}
#ifndef OCTMULTIPAIRDEFECTS_INCLUDE
int main(int argc,char**argv){assert(argc==3);pairdefects120::run(argv[1],argv[2]);}
#endif
