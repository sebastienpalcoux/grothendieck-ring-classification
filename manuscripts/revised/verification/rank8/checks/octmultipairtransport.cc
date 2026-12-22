// Conductor 120, two primitive columns. C++17, assertions enabled.
// Read the split projections and the outputs of octmultipairbalanced.
#define OCTMULTIPAIRBALANCED_INCLUDE
#include "octmultipairbalanced.cc"

namespace transport120 {
using namespace pairbalanced120;
using pairbalanced120::Profile;
void half(const Grid&G,const Matrix&M){
    auto system=G.system(M);
    for(int t:{G.k,G.l}){
        auto A=system.T;
        System::Row z{};z[t+7]=System::m/32;
        assert(!A.add(z));
    }
}
void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream src(argv[2],ios::binary),flags(argv[3],ios::binary),cases(argv[4],ios::binary);
    ofstream dst(argv[5],ios::binary),out(argv[6],ios::binary),kinds(argv[7],ios::binary);
    assert(src&&flags&&cases&&dst&&out&&kinds);
    Clip c;Signed a;
    set<int>P,I;set<Basis>E;
    int n=0,kept=0;
    map<Profile,array<int,2>> stats;
    while(a.read(src)){
        int flag=flags.get(),kind=cases.get();n++;
        assert(0<flag&&flag<=64&&0<=kind&&kind<8);
        auto&r=L.at(a.pos-1);
        if(pairmask(r)==9){
            assert(flag==64&&!kind&&!a.xy[2]&&!a.xy[8]&&!a.xy[5]&&!sharp(r));
            Profile p{r.p[12]/2048,r.p[13]/2048,r.p[8]/2048,r.p[9]/2048};
            int e=c.tighten(r,a,other_label(9));
            auto&W=c.E[e];
            Grid G(9,r,O.at(r.id),W);
            half(G,matrix(r,a));
            stats[p][bool(a.xy[11])]++;
            if(p[0]==16){assert(!a.xy[11]);continue;}
        }
        a.write(dst);out.put(char(flag));kinds.put(char(kind));kept++;
        P.insert(a.pos);I.insert(r.id);E.insert(r.E);
    }
    dst.close();out.close();kinds.close();
    assert(n==9334&&src.eof()&&flags.get()==-1&&cases.get()==-1);
    assert(dst&&out&&kinds);
    for(auto&[k,u]:stats)
        cout<<"Profile "<<k[0]<<" "<<k[1]<<" "<<u[0]<<" "<<u[1]<<endl;
    cout<<"Retained "<<kept<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRTRANSPORT_INCLUDE
int main(int argc,char**argv){assert(argc==8);transport120::run(argv);}
#endif
