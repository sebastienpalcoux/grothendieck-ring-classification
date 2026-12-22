// The phase-one support at five in the first profile of oct60separate.
#define OCT60_SHARED_EXTRA
#include "oct60shared.cc"
namespace fifthcontact1791 {
using namespace gg;
namespace ts=twosupport1791;
using Codes=set<int>;
Codes units(const Basis&A){
    auto B=gain::sum_order(A);
    vector<F> L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    Codes codes;
    auto visit=[&](auto&&self,int i,F a)->void{
        if(i<8){
            for(int j=0;j<16;j+=D[i][i],a=a+D[i])self(self,i+1,a);
            return;
        }
        a=gain::reduce(a,16);
        if(residue(a)!=one||ts::projective(a,16)!=a||rem(pairing(a,one),32))return;
        for(auto s:ts::classes16(a))codes.insert(s.code);
    };
    visit(visit,0,{});
    return codes;
}
bool contact(const vector<const Orbit*>&rows,const Codes&codes){
    bool allow=false;
    for(auto p:rows)if(p->cost[1]){
        const auto& c=p->rows[0];
        if((c[0].norm()&1)&&(!codes.count(510)||p->rows.size()!=2)){
            if(codes.count(510))allow=true;
            continue;
        }
        assert(p->rows.size()==2&&count(rows.begin(),rows.end(),p)<=2);
        for(int g=0;g<8;g++){
            assert(abs(c[0].a)==4&&c[0].b&&abs(c[g].b)==abs(c[0].b));
            assert(c[g].a==c[0].a*(1-2*(g/2%2)));
            assert(c[g].b==c[g&2].b*(1-2*(g%2)));
        }
    }
    return allow;
}
template<class Action>void run(Action action){
    int total=0,cut=0,more=0;set<int> orders;
    map<int,Codes> sets;
    map<int,Vec<2>> counts;
    const energy1791::Key match={32,32,16,16,16,16,0,32,32,0,0,0};
    shared1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==match){
            if(!sets.count(j))sets[j]=units(H);
            ++counts[j][0];
            vector<vector<const Orbit*>> options;
            fiveorbit1791::classes5(e.w,p,true,0,&options);
            bool possible=false;
            for(auto& row:options)if(contact(row,sets[j]))possible=true;
            if(!possible){++cut;return;}
            assert(j==33);
            for(auto& row:options)if(contact(row,sets[j]))
                for(auto x:row)if(x->cost[1])assert(x->rows.size()==8);
            if(z[V+2]*z[V+4]<0){
                auto a=p;
                auto&b=a[0].rows;
                b.erase(remove_if(b.begin(),b.end(),[](const Orbit*o){
                    return o->cost[1]&&o->rows.size()!=8;
                }),b.end());
                res1670::Solver solver;
                assert(solver.build(e.w,a)&&!solver.meet());
                ++more;return;
            }
            ++counts[j][1];
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(cut==130&&more==4&&total==458&&orders.size()==26);
    assert(sets.size()==6&&counts[33][1]==8);
    for(auto&[j,c]:sets){
        for(int x:c)assert(x==120||x==128||x==129||x==262||x==263||(j==33&&x==510));
        cout<<"Contact order "<<j<<" "<<counts[j][0]<<" "<<counts[j][1];
        for(int t:c)cout<<" "<<t;
        cout<<endl;
    }
    cout<<"Fifth contact "<<cut<<" "<<more<<" "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_FIFTHCONTACT_EXTRA
int main(){wide::init();energy1791::read();fifthcontact1791::run([](auto&&...){});}
#endif
