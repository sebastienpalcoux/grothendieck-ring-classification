// Contact at three on a non-regular group carrying types 2 and 7.
// Inputs are the projection catalog and the 4264 records at m=1.
#define OCTMULTIFOURMESH_INCLUDE
#include "octmultifourmesh.cc"
namespace quarterapart120 {
using namespace fourmesh120;
using twins120::Banks;
using twins120::Restrict;
void run(char**a){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(a[1]);auto O=basefour::orders(5,0);
    Restrict R;ifstream f(a[2],ios::binary);
    assert(f);map<pair<int,int>,int> types;set<int>S;Signed b;
    int ct=0,k=0,z=0;
    while(b.read(f)){
        auto&r=L.at(b.pos-1);auto x=mass(r);
        assert(x[5]==8);
        int j=R.get(r,b,hm(x),2);assert(j>=0);
        auto[it,fresh]=types.try_emplace(make_pair(j,r.id));
        if(fresh)it->second=classify(data(R.E.at(j),O.at(r.id),1),1);
        if(it->second!=3)continue;
        int e=R.get(r,b,hm(x),3);ct++;assert(e>=0);
        if(!S.insert(e).second)continue;
        Banks W(R.E.at(e));
        for(auto&u:W.get(0,0))assert(u.leading);
        assert(!W.get(0,0).empty());
        auto&v=W.get(150,0);
        if(!v.empty())k++;
        z+=v.size();
        for(auto&u:v)assert(!u.leading);
    }
    assert(f.eof()&&ct==2324&&S.size()==6&&k==1&&z==32);
    cout<<"Mask 150 "<<ct<<" "<<S.size()<<" "<<k<<" "<<z<<endl;
}
}
int main(int n,char**v){assert(n==3);quarterapart120::run(v);}
