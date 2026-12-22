// The remaining half-mass pair. Input as in oct60twosupport.
#define OCT60_SECONDPAIR_EXTRA
#include "oct60secondpair.cc"
namespace period1791 {
using namespace fourphase1791;
bool contact(const Orbit&o){
    return o.cost[1]&&o.rows.size()==8&&o.rows[0][0].norm()%2==0;
}
bool forbidden(const Orbit&o){
    if(!o.cost[2]||o.rows[0][0].norm()%2)return false;
    const auto&c=o.rows[0];
    for(int i=0;i<8;i++)if(c[i].a||c[i].b!=c[0].b*(1-2*(i%2)))return true;
    return false;
}
int test(const Regular&w,Phases&p){
    Moments O(w,p,5);
    Span primitive;
    assert(p[6].cost==D5{});
    for(int i:{4,5}){
        Graph H;
        if(!H.init(p[i],O))return 1;
        O.y=O.y-H.r()-H.r();primitive.include(H.l);
    }
    O.project(primitive);
    // Force both a possible contact at five and a nonpure row at twelve.
    vector<Extra> u;
    for(auto a:p[0].rows)if(contact(*a))
    for(auto b:p[0].rows)if(forbidden(*b)){
        auto cap=minus5(p[0].cost,a->cost);Key k=O.keys.at(a);
        if(a!=b){
            if(!below(b->cost,cap))continue;
            cap=minus5(cap,b->cost);k=k+O.keys.at(b);
        }
        u.push_back({cap,k});
    }
    Graph g[4];Key y=O.y;
    for(int i=0;i<4;i++){
        if(!g[i].init(p[i],O,u))return 1;
        y=y-g[i].r();
    }
    for(int round=0;round<4;round++)for(int i=0;i<4;i++){
        Span l;
        for(int j=0;j<4;j++)if(i!=j)l.include(g[j].l);
        if(!restrict(g[i],l,y))return 1;
    }
    Pairs a,b;
    a.init(g,0,y);b.init(g,2,y);
    return meets(a,b)?0:2;
}
template<class Action>void run(Action action){
    int total=0,cut=0;
    set<int> orders;
    secondpair1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(secondpair1791::profile(z)){
            assert(j==38&&(H[5]==F{0,0,0,0,0,4,0,4}));
            assert(period1791::test(e.w,p));
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Period "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==2&&total==202&&orders.size()==21);
}
}
#ifndef OCT60_PERIOD_EXTRA
int main(){wide::init();energy1791::read();period1791::run([](auto&&...){});}
#endif
