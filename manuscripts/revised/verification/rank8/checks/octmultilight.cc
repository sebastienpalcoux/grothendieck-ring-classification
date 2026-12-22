// Additional real bounds at q=32, with dyadic order sixteen.
// C++17, assertions enabled. Files in the working directory.
// Run without arguments, or supply j and the input and output paths.
// The input in the latter case consists of the records of octmultilow.
#define OCTMULTILOW_INCLUDE
#include "octmultilow.cc"

namespace light120 {
using namespace low120;

Bounds32 bounds(){
    Bounds32 Z;
    gp::addweights(Z);
    ll x,y,t,a;int count=0;
    ifstream h("octmultilight.txt");assert(h);
    while(h>>x>>y>>t){
        assert(max({abs(x),abs(y),abs(t)})<=150000000&&t>=0);
        Coeff A{},B{};
        for(int i=0;i<7;i++){
            assert(h>>a);assert(abs(a)<=50000);
            A[i]=-a*a;B[i]=20000*a;
        }
        Z.V.emplace_back(Cut(100*x,100*y,100*t,0,A,B),true);
        count++;
    }
    assert(h.eof()&&count==323);
    return Z;
}

using Power=array<int,17>;
Power power_data(const LowRecord&r){
    Power a=r.p;
    // Positions 1,14,15,16 are immaterial for these tests.
    a[1]=a[14]=a[15]=a[16]=0;
    return a;
}

vector<LowRecord> filter(const vector<LowRecord>&rows){
    const auto Z=bounds();
    const auto o=low120::slots();
    map<Power,bool> checked;
    vector<LowRecord> out;
    for(auto&r:rows)if(r.ny){
        auto p=power_data(r);
        auto[it,fresh]=checked.emplace(p,false);
        if(fresh){
            Spec a{};a[o[0]]=D;
            for(int i=1;i<18;i++)a[o[i]]=p[i-1];
            it->second=Z.ok(a,2,int(Z.V.size()));
        }
        if(it->second)out.push_back(r);
    }
    return out;
}

vector<LowRecord> make_rows(int j){
    auto O=basefour::orders(5,j);
    Bounds32 cost;gp::addweights(cost);
    Counts c{};Projected P(c);
    low120::run(j,O,cost,c,P);P.flush();
    return move(P.rows);
}

void report(int j,const vector<LowRecord>&rows,ostream*out=nullptr){
    set<Power> before,after;set<int> ids;
    for(auto&r:rows)if(r.ny)before.insert(power_data(r));
    auto L=filter(rows);
    ll count=0;
    for(auto&r:L){
        after.insert(power_data(r));ids.insert(r.id);count+=r.ny;
        if(out)r.write(*out);
    }
    if(out)assert(*out);
    cout<<"Power "<<j<<" "<<before.size()<<" "<<after.size()
        <<" "<<ids.size()<<" "<<L.size()<<" "<<count<<endl;
}
}
#ifndef OCTMULTILIGHT_INCLUDE
int main(int argc,char**argv){
    using namespace light120;
    if(argc==1){
        low120::init();
        for(int j:{2,0})report(j,make_rows(j));
        return 0;
    }
    assert(argc==4);
    int j=stoi(argv[1]);assert(j==0||j==2);
    next120::cuts("octmultinext.txt");
    vector<LowRecord> rows;
    ifstream f(argv[2]);assert(f);
    LowRecord r;while(r.read(f))rows.push_back(r);
    assert(f.eof()&&rows.size()==(j?43354:234219));
    ofstream g(argv[3]);assert(g);
    report(j,rows,&g);
}
#endif
