// Check the parity pairing against the primitive types on each lift.
// Arguments: projection catalog and the list of 4264 signed lifts.
#define OCTMULTIFOURMESH_INCLUDE
#include "octmultifourmesh.cc"
namespace quarterouter120 {
using namespace fourmesh120;
using twins120::Restrict;
using twins120::Low;
using twins120::Traits;
void run(char**a) {
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(a[1]); auto O=basefour::orders(5,0);
    Restrict R;
    ifstream f(a[2],ios::binary);
    assert(f);
    map<pair<int,int>,int> types;
    map<pair<int,int>,Low> systems;
    Signed b; int n=0,count[2]={};
    while(b.read(f)){
        ++n;
        auto&r=L.at(b.pos-1); auto x=mass(r); int m=x[5]/8;
        assert(m==1);
        int j=R.get(r,b,hm(x),2);
        assert(j>=0);
        auto [it,fresh]=types.try_emplace(make_pair(j,r.id));
        if(fresh)it->second=classify(data(R.E.at(j),O.at(r.id),1),1);
        int type=it->second;
        assert(type==2||type==3);
        ++count[type-2];
        for(int w:{2,3}){
            int e=R.get(r,b,hm(x),w);
            assert(e>=0);
            auto [st,start]=systems.try_emplace(make_pair(e,r.id));
            if(start)st->second.parity(O.at(r.id),R.E.at(e));
            auto u=st->second;
            u.known(r.p); impose(u,x,b);
            Traits t(r,b,w);t.tighten(u);
            for(int i=2;i<=3;i++){
                int l=(type==2?i+2:7-i);
                edge120::System::Row z{};z[7+i]=z[7+l]=128;
                auto T=u.T;assert(!T.add(z));
                if(w==3){
                    z={}; z[14+i]=z[14+l]=128;
                    T=u.T;assert(!T.add(z));
                }
            }
        }
    }
    assert(n==4264&&f.eof());
    cout<<"Second "<<count[0]<<" "<<count[1]<<endl;
}
}
int main(int n,char**v){
    assert(n==3);quarterouter120::run(v);
}
