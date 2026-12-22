// The two lattices at (2,7) with zero Y_120. C++17 with assertions.
// Inputs are the catalog and the files of octmultipairtrace.
#define OCTMULTIPAIRTRACE_INCLUDE
#include "octmultipairtrace.cc"

namespace paircontact120{
using namespace pairtrace120;
using pairwhole120::signature;
int code(F z,int n,bool ind){
    auto p=second120::profile(z,n,ind);
    assert(p);
    int c=0;auto a=mododd(radical(p->second),3);
    for(int i=0;i<8;i++)if(a[i])c|=1<<i;
    return c*2+(p->first&1);
}
void check(const Basis&E){
    auto W=doubled(E);int q=0;
    induction(W).each([&](F z){
        z=residue(z,16);
        if(six120::C.good(z,0,true)){
            assert(code(z,0,true)==32);
            ++q;
        }
        return false;
    });
    cout<<"Induction "<<q<<endl;
    for(int n:{4,8}){
        auto L=kernel(W,150);
        for(int i=0;i<n;i++)cut(L);
        assert(L.size()>=2);
        F scale=power(half(power(rho,4,32)),n/4,16);
        map<pair<int,int>,int> table;
        Slice(L,n).each([&](F z){
            z=residue(z,16);
            if(!six120::C.good(z,n,false))return false;
            auto p=second120::profile(z,n,false);assert(p);
            int k=signature(p->first);
            F b=times2(z,scale,16);
            if(residue(b,2)!=::one)return false;
            for(int h:{1,2}){
                if(times2(act(h,b)-b,power(rho,2,4),4)!=F{})return false;
            }
            int t=code(z,n,false);
            assert((t==3&&(k==1||k==2))||(t==4&&(k==4||k==7)));
            table[{t,k}]++;return false;
        });
        cout<<"Four "<<n;
        for(auto&[k,v]:table)cout<<" "<<k.first<<","<<k.second<<","<<v;
        cout<<endl;
    }
}
void run(char**argv){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(argv[1]);Clip c;Signed a;set<int> seen;
    ifstream src(argv[2],ios::binary),flags(argv[3],ios::binary);assert(src&&flags);
    int n=0,ok=0;
    while(a.read(src)){
        assert(flags.get()==64);n++;
        auto&r=L.at(a.pos-1);
        if(pairmask(r)!=9||a.xy[11])continue;
        ok++;
        int e=c.tighten(r,a,other_label(9));
        if(seen.insert(e).second)check(c.E.at(e));
    }
    assert(src.eof()&&flags.get()==-1);
    assert(n==672&&ok==180&&seen.size()==2);
}
}
#ifndef OCTMULTIPAIRCONTACT_INCLUDE
int main(int n,char**v){assert(n==4);paircontact120::run(v);}
#endif
