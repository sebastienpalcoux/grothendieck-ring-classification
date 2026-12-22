// Integral columns and primitive types at conductor 120.
// Arguments: split projections, input lifts, output lifts.
#define OCTMULTIFOURMESH_INCLUDE
#include "octmultifourmesh.cc"
namespace quarterframe120 {
using namespace fourmesh120;
using twins120::Restrict;
using twins120::Low;
void check(Low& u) {
    for(int i=2;i<6;i++)for(int j:{7,14}){
        auto A=u.T;
        edge120::System::Row z{};z[i+j]=8192/32;
        assert(!A.add(z));
    }
}
void run(char**a){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(a[1]);auto O=basefour::orders(5,0);
    Restrict R;
    ifstream f(a[2],ios::binary);ofstream out(a[3],ios::binary);
    assert(f&&out);
    map<pair<int,int>,pair<Low,int>> systems;
    map<array<int,4>,int> counts;set<Basis>E;set<int>P,I;
    Signed b;int n=0,h=0;
    while(b.read(f)){
       ++n;auto&r=L.at(b.pos-1);auto&p=r.p;
       auto x=mass(r);int w=bmin(x),m=p[6]/16384;
       assert(w==(m==1?2:3)&&hm(x)==4);
       int e=R.get(r,b,hm(x),w);assert(e>=0);
       auto&U=R.E[e];
       auto[it,fresh]=systems.try_emplace(make_pair(e,r.id));
       auto&[q,kind]=it->second;
       if(fresh){
          q.parity(O.at(r.id),U);
          kind=classify(data(U,O.at(r.id),m),m);
       }
       auto t=q;t.known(p);impose(t,x,b);
       check(t);
       ++counts[{kind,p[8]/2048,p[12]/2048,p[13]/2048}];
       if(kind!=1){
          b.write(out);++h;P.insert(b.pos);I.insert(r.id);E.insert(r.E);
       }
    }
    assert(n==6796&&f.eof());out.close();assert(out);
    for(auto&[x,k]:counts){cout<<"Type";for(auto v:x)cout<<" "<<v;cout<<" "<<k<<endl;}
    cout<<"Left "<<h<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
int main(int argc,char**argv){assert(argc==4);quarterframe120::run(argv);}
