// A common parity on all four active columns, C++17 with assertions.
// Arguments: projection catalog, quarterframe records, quarterthird records.
#define OCTMULTIQUARTERLINK_INCLUDE
#include "octmultiquarterlink.cc"
namespace quartercommon120{
using namespace quarterlink120;
using quarterlink120::Input;
using quarterlink120::Traits;
using quarterlink120::Low;

bool forced(const Low&u,int bit){
    auto t=u.T;
    edge120::System::Row w{};
    w[14]=edge120::System::m>>bit;
    return !t.add(w);
}
void run(const char*prefix,const char*frame,const char*third){
    Input D(prefix,frame,third);
    int weak=0,strong=0;
    D.each([&](int m,const Low&u,const Traits&t){
        if(m!=1)return;
        assert(t.b[0]==16&&!t.b[1]);
        assert(forced(u,5));
        if(forced(u,6))++strong;
        else{assert(!t.X[0]);++weak;}
    });
    assert(weak==336&&strong==3928);
    cout<<"Fourth "<<weak<<" "<<strong<<endl;
}
}
#ifndef OCTMULTIQUARTERCOMMON_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);
    quartercommon120::run(argv[1],argv[2],argv[3]);
}
#endif
