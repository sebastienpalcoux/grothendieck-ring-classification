// Positive mass at sixty, q=32, j=2. Run with the projection of octmultisparse.
#define OCTMULTIWAVE_INCLUDE
#include "octmultiwave.cc"
namespace extra120 {
using namespace low120;
using Profile=array<int,17>;
Profile profile(const Spec& u){
    Profile a{};int j=0;
    for(int i:{40,41,42,43,44,45,46,47,48,49,50,51,52,55,59,62,66}){
        assert(!(u[i]%(D/32)));a[j++]=u[i]/(D/32);
    }
    return a;
}
struct Entry {
    int id;
    Spec u;
    Basis E;
    int position;
    bool read(istream& in){
        if(!(in>>id))return false;
        for(int& x:u)assert(in>>x);
        for(auto& r:E)for(int& x:r)assert(in>>x);
        assert(in>>position);
        return true;
    }
    void write(ostream& out)const{
        out<<id;
        for(int x:u)out<<" "<<x;
        for(auto& r:E)for(int x:r)out<<" "<<x;
        out<<" "<<position<<"\n";
    }
};
struct Extra:Visitor{
    map<Profile,int> rules;
    map<Basis,vector<pair<F,int>>> cache;
    set<Profile> used;
    int pos=0,all=0,cut=0,left=0;
    set<int> pa,pb,oa,ob;
    set<Basis> lat;
    map<set<int>,int> types;
    ostream* output=nullptr;
    Extra(){
        ifstream f("octmultiextra.txt");assert(f);
        int split;Profile p;
        while(f>>split){
            assert(split==0||split==4);
            for(int& x:p)assert(f>>x);
            string line;assert(getline(f,line));
            assert(rules.emplace(p,split).second);
        }
        assert(rules.size()==22);
    }
    bool prefix(const Prefix&)override{++pos;return true;}
    virtual void remaining(const Assignment&,const vector<pair<F,int>>&){}
    void visit(const Assignment&s)override{
        ++all;pa.insert(pos);oa.insert(s.id);
        Profile p=profile(s.u);
        used.insert(p);
        if(!rules.at(p)){++cut;return;}
        auto [it,add]=cache.try_emplace(s.E);
        if(add){
           auto W=s.E;
           for(auto& x:W)x=2*x;
           six120::Slice L(six120::strip(six120::kernel(W,255),2),2);
           L.each([&](F z){
               auto c=wave120::colour(z);
               if(c.signature==0)for(int k=1;k<16;k+=2)it->second.emplace_back(residue(k*z,16),c.code);
               return false;
           });
        }
        vector<pair<F,int>> v;
        set<int> codes;
        for(auto&[z,c]:it->second)if(s.L.affine(s.eq,z)){
            codes.insert(c);
            if(c!=3)v.emplace_back(z,c);
        }
        ++types[codes];
        if(v.empty())return;
        ++left;pb.insert(pos);ob.insert(s.id);lat.insert(s.E);
        if(output)Entry{s.id,s.u,s.E,pos}.write(*output);
        remaining(s,v);
    }
    void report(){
        assert(used.size()==rules.size());
        cout<<"Lifts "<<pos<<" "<<all<<" "<<pa.size()<<" "<<oa.size()<<" "<<cut<<endl;
        for(auto& [k,n]:types){
            cout<<"Codes "<<n;
            for(int c:k)cout<<" "<<c;
            cout<<endl;
        }
        cout<<"Left "<<left<<" "<<pb.size()<<" "<<ob.size()<<" "<<lat.size()<<endl;
    }
};
void run(istream&in,Extra&v){
    low120::init();
    auto O=basefour::orders(5,2);
    map<int,vector<LowRecord>> pool;
    LowRecord r;int m=0;
    while(r.read(in))if(r.ny&&r.p[2]>0){pool[r.id].push_back(r);++m;}
    assert(m==1357);
    Counts c{}; Bounds32 cost;addweights(cost);
    for(auto&[id,z]:pool)replay(2,O[id],z,cost,c,v);
    cout<<"Signed "<<m;
    for(int i=8;i<=15;i++)cout<<" "<<c[i];
    cout<<endl;
    v.report();
}
}
#ifndef OCTMULTIEXTRA_INCLUDE
int main(int n,char**c){
    assert(n==3);
    ifstream in(c[1]);assert(in);
    ofstream out(c[2]);assert(out);
    extra120::Extra v;v.output=&out;
    extra120::run(in,v);
    assert(out);
}
#endif
