// Three active modes of conductors 8, 24 and 60. C++17 with assertions.
#define OCTMULTIMIXED_INCLUDE
#include "octmultimixed.cc"

namespace quarter120::many::three {
struct Test:DFS<32>{
    using DFS<32>::DFS;
    void finish(const State&)override{
        ++nfit;
        int count=0;
        for(int i:choices){
            const auto& y=t.rows[i];
            if(!y.u[2])continue;
            ++count;
            // In the row order (12,60,8,40,24,120,5), mask 20
            // requires just 8 and 24, binary indices 2 and 3.
            assert(y.n==6&&y.size==2&&y.u[2]==128&&y.mask==20);
        }
        assert(count==1);
    }
};
void codes(const Basis&E){
    for(auto [z,k]:op(E,255,2).zs)assert(colour(z,2).code==4428);
    for(auto [z,k]:op(E,12,6).zs){
        int x=colour(z,6).code;
        assert(x==162||x==163);
    }
}

struct Stats{
    int lifts=0,initial=0,left=0,fit=0;
    map<vector<int>,pair<int,int>> done;
    void check(Many&A,int den){
        assert(A.calls<=A.L);
        ++lifts;
        initial+=int(A.rows.size());
        // All remaining calculations use only the X's, the fixed
        // mass profile and the row list in the indicated order.
        vector<int> key;
        for(int j=0;j<7;j++){
            key.push_back(A.S.a[off+X12+j]);
            key.push_back(A.B.lim[14+j]);
            int l=indices[j];
            if(A.m.a[l])key.push_back(A.B.lim[loc[l]]);
        }
        for(auto& y:A.rows){
            key.push_back(y.size);key.push_back(y.n);
            for(int a:y.x)key.push_back(a);
            for(int a:y.u)key.push_back(a);
        }
        auto[it,fresh]=done.try_emplace(move(key));
        if(fresh){
            Calc D(A,den);
            for(auto&y:A.rows)D.coeff(y.u);
            for(int j=0;j<10;j++){
                int n=int(A.rows.size());
                if(mark(A,den)==n)break;
            }
            Test V(A,den);V.cap=10000000;V.lim=10000000;V.rec(0);
            assert(V.calls<=V.lim&&V.trial<=V.cap);
            if(den==8)assert(!V.nfit);
            it->second={int(A.rows.size()),V.nfit};
        }
        left+=it->second.first;
        fit+=it->second.second;
    }
};

void verify(istream&in){
    prepare();six120::C.init();
    Vac v(32,Basis{},Gram(32,Basis{},{}),3);
    Entry r;
    map<int,Modes> profiles;
    map<int,G23> matrices;
    const auto O=basefour::orders(5,2);
    Stats stats[2];
    set<Basis> lattices;
    int total=0,rest=0;
    set<int> orders,projections;
    const int keys[17]={40,41,42,43,44,45,46,47,48,49,50,51,52,55,59,62,66};
    const int profile[3][17]={
       {28,32,0,16,8,16,16,32,0,16,16,32,0,-16,24,0,-8},
       {32,24,8,12,12,24,8,32,0,16,16,32,0,-8,32,-8,-16},
       {32,24,8,16,0,16,16,32,0,32,0,16,16,-16,32,8,-16}
    };
    while(r.read(in)){
        ++total;
        int j=r.u[52]?2:(r.u[46]==32768?0:1);
        assert(!r.u[25]&&!r.u[26]&&r.u[27]==(j==2?32768:16384));
        for(int i=0;i<17;i++)assert(r.u[keys[i]]==2048*profile[j][i]);
        if(j==2){++rest;orders.insert(r.id);projections.insert(r.position);continue;}
        if(j==0&&lattices.insert(r.E).second)codes(r.E);
        auto[it,f]=profiles.try_emplace(j,r.u);
        auto& m=it->second;
        if(f)m.vectors();
        Stable S(r.u,2,v);
        Mat c=S.C;for(auto&z:c)z=z.divide(11);
        Pri P(m,c);P.search(P.h-1);
        FSpace H(5,S);assert(H.lambda()&&H.gamma());
        if(!matrices.count(r.id))matrices.emplace(r.id,common(O.at(r.id)));
        Many A(P,r.u,S,H,matrices.at(r.id),r.E);
        stats[j].check(A,j==0?16:8);
    }
    assert(in.eof());
    cout<<"Input "<<total<<" "<<lattices.size()<<endl;
    for(auto&v:stats)cout<<"Count "<<v.lifts<<" "<<v.initial<<" "<<v.left<<" "<<v.fit<<endl;
    cout<<"Left "<<rest<<" "<<projections.size()<<" "<<orders.size()<<endl;
}
}
int main(int argc,char**argv){
    assert(argc==2);
    ifstream in(argv[1]);assert(in);
    quarter120::many::three::verify(in);
}
