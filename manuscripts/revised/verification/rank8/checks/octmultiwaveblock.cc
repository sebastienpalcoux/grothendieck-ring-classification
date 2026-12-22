// A single geometric block on induction at three. The optional output
// stores order index, signed coefficients and final trace lattice.
#define OCTMULTIWAVEFULL_INCLUDE
#include "octmultiwavefull.cc"

namespace wave_block {
using namespace wave_full;
int type(F z){
    auto c=wave120::colour(z);
    if(c.signature!=0)return 0;
    switch(c.code){
        case 162:return 2;
        case 4428:return 4;
        case 164:return 6;
        case 2:case 4592:return 0;
        default:assert(false);return 0;
    }
}
using Units3=vector<pair<F,int>>;
Units3 generate(Basis W){
    for(auto&r:W)r=2*r;
    Units3 list;
    Slice B(strip(kernel(W,255),2),2);
    B.each([&](F z){
        z=residue(z,16);
        int h=type(z);
        if(h)for(int k=1;k<16;k+=2)list.emplace_back(residue(k*z,16),h);
        return false;
    });
    return list;
}
struct Signed {
    int id;
    Spec a;
    Basis E;
    bool read(istream&in){
        if(!(in>>id))return false;
        for(int&x:a)assert(in>>x);
        for(auto&r:E)for(int&x:r)assert(in>>x);
        return true;
    }
    void write(ostream&out)const{
        out<<id;
        for(int x:a)out<<" "<<x;
        for(auto&r:E)for(int x:r)out<<" "<<x;
        out<<"\n";
    }
};
struct Block:Full {
    map<Basis,Units3> chosen;
    map<int,array<ll,4>> table;
    set<Basis> cells3;
    set<int> ids3;
    ostream* output=nullptr;
    virtual void finish(const Assignment&,const List&,int){}
    void rest(const Assignment&s,const List&v)override{
        assert(!s.u[off+X12+3]);
        auto&c=table[peak120::key(s.u)[0]];
        ++c[0];
        auto [it,b]=chosen.try_emplace(s.E);
        auto&A=it->second;
        if(b)A=generate(s.E);
        if(A.empty())return;
        ++c[1];
        int m=0;
        for(auto&[z,t]:A)if(s.L.affine(s.eq,z))m|=1<<t;
        if(!m)return;
        ++c[2];
        assert(m==84||m==20);
        if(m==20)++c[3];
        cells3.insert(s.E);ids3.insert(s.id);
        if(output)Signed{s.id,s.u,s.E}.write(*output);
        finish(s,v,m);
    }
    void stats(){
        int n=0;
        for(auto&[k,r]:table){
            cout<<"At three "<<k;
            for(auto x:r)cout<<" "<<x;
            n+=r[2];cout<<endl;
        }
        cout<<"Block "<<n<<" "<<ids3.size()<<" "<<cells3.size()<<endl;
    }
};
void run(istream&in,Block&v){
    peak120::run(in,v);
    v.totals();v.last();v.stats();
}
}
#ifndef OCTMULTIWAVEBLOCK_INCLUDE
int main(int n,char**c){
    assert(n==2||n==3);ifstream in(c[1]);assert(in);
    ofstream out;
    wave_block::Block v;
    if(n==3){out.open(c[2]);assert(out);v.output=&out;}
    wave_block::run(in,v);
}
#endif
