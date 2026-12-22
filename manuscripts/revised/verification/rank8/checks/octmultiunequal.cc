// The profile with masses 3/4 and 1/4 at eight and sixty.
// C++17 with assertions. Input is the output of octmultihalfentry.
#define OCTMULTIHALFENTRY_INCLUDE
#include "octmultihalfentry.cc"
namespace quarter120 {
namespace unequal {
void run(istream&in){
    prepare();six120::C.init();
    const auto orders=basefour::orders(5,2);
    Vac v(32,Basis{},Gram(32,Basis{},{}),3);
    map<int,G23> common_rows;
    set<Basis> lattices;
    int all=0,lifts=0,other=0,multisets=0,contacts=0;
    Entry r;
    while(r.read(in)){
        ++all;
        if(r.u[26]||r.u[48]||r.u[50]||r.u[52])continue;
        if(r.u[46]==16384){++other;continue;}
        if(r.u[46]!=49152)continue;
        ++lifts;
        assert(r.u[25]==0&&r.u[27]==16384);
        assert((extra120::profile(r.u)==extra120::Profile{
            32,28,4,16,8,8,24,32,0,32,0,32,0,-16,32,8,-16}));
        if(lattices.insert(r.E).second){
            for(auto [z,k]:glob::op(r.E,255,2).zs){
                int c=glob::colour(z,2).code;
                assert(c==163||c==165);
            }
            for(auto [z,k]:glob::op(r.E,254,2).zs){
                int c=glob::colour(z,2).code;
                assert(k==5&&c!=163&&c!=165);
            }
            for(int m:{36,60,102,164})for(auto [z,k]:glob::op(r.E,m,6).zs){
                int c=glob::colour(z,6).code;
                if(c==163||c==165)assert(m==164&&k==7);
            }
        }
        auto i=common_rows.find(r.id);
        if(i==common_rows.end())i=common_rows.emplace(r.id,common(orders.at(r.id))).first;
        Stable S(r.u,2,v);
        FSpace H(5,S);assert(H.lambda()&&H.gamma());
        Rows t(r.u,S,H,i->second,r.E);
        assert(t.div==14&&t.calls<=t.L);
        Fit f(t);f.run();assert(f.work<=f.lim);
        for(auto& ids:f.fits){
            ++multisets;
            vector<int> smaller,larger;
            for(int j:ids){
                const auto& y=t.rows[j];
                if(y.n==2){
                    smaller.push_back(required(y));assert(y.size==4&&y.x[2]==8);
                }else{
                    assert(y.n==6&&y.x[2]==16);
                    larger.push_back(j);
                }
            }
            sort(smaller.begin(),smaller.end());
            assert((smaller==vector<int>{38,102}));
            if(larger.size()==2&&larger[0]==larger[1]&&required(t.rows[larger[0]])==36)++contacts;
            else for(int j:larger)assert((required(t.rows[j])&~164)||larger.size()==2);
        }
    }
    assert(in.eof());
    cout<<"Lifts "<<all<<" "<<other<<" "<<lifts<<" "<<lattices.size()<<endl;
    cout<<"Multisets "<<multisets<<" "<<contacts<<endl;
}
}
}
#ifndef OCTMULTIUNEQUAL_INCLUDE
int main(int argc,char**argv){
    assert(argc==2);ifstream input(argv[1]);assert(input);
    quarter120::unequal::run(input);
}
#endif
