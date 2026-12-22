// Four entries at dyadic twist -1. Same input as oct60twosupport.
#include "verification.hpp"
#include <functional>
#define OCT60_SQUAREMIX_EXTRA
#include "oct60squaremix.cc"

namespace fiveorbit1791 {
using namespace gg;
using res1670::RowV;
using res1670::lin;
using Choice=pair<vector<const Orbit*>,RowV>;

bool shape(const vector<const Orbit*>& rows){
    int n=0, m=0;
    for(auto p:rows)for(auto& c:p->rows){
        int x=c[0].a;
        if(abs(x)!=4)return false;
        for(int g=0;g<8;g++){
            if(c[g].a!=x*(1-2*(g/2%2)))return false;
            if(c[g].b!=c[g&2].b*(1-2*(g%2)))return false;
        }
        if(c[0].b%4==0)return false;
        if(c[0].b!=c[2].b)m|=2;
        if(c[0].b!=-c[2].b)m|=1;
        n++;
    }
    return n==4 && (rows.size()==1 || m!=3);
}
int classes5(const Regular& w,const span1791::Phases& phases,bool both=false,int shift=0,
             vector<vector<const Orbit*>>* selected=nullptr){
    RowV y=res1670::moment(res1670::indrows(w),w,true);
    int D=y.size();y.resize(D+35);
    res1670::Lattice L(D+35);
    vector<Choice> options[2];
    for(int l=0;l<7;l++){
        auto &S=phases[l];int f=l==4||l==5?2:1;
        vector<pair<const Orbit*,RowV>> list;
        for(int i=0;i<5;i++){
            assert(S.cost[i]%8==0);
            y[D+l*5+i]=-S.cost[i]*f/8;
        }
        for(auto p:S.rows){
            RowV x=res1670::moment(p->rows,w,false);
            x.resize(D+35);
            for(int i=0;i<5;i++){
                assert(p->cost[i]%8==0);
                x[D+l*5+i]=p->cost[i]/8;
            }
            if(!p->cost[1]&&(!both||!p->cost[0]))L.test(move(x));
            else {assert(l>=shift&&l<shift+2);list.emplace_back(p,move(x));}
        }
        if(l<shift||l>=shift+2)continue;
        Choice u;u.second.resize(D+35);
        auto visit=[&](auto&& self,D5 cap,int j)->void{
            if(!cap[1]&&(!both||!cap[0])){options[l-shift].push_back(u);return;}
            for(int i=j;i<int(list.size());i++){
                auto& [p,r]=list[i];
                if(!below(p->cost,cap))continue;
                u.first.push_back(p);lin(u.second,1,r);
                self(self,minus5(cap,p->cost),i);
                lin(u.second,-1,r);u.first.pop_back();
            }
        };
        visit(visit,S.cost,0);
    }
    // Canonical residues in the quotient by L. The reduction uses
    // the stored pivot multiples, including all annihilator rows.
    auto canonical=[&](RowV v){
        for(int i=0;i<int(v.size());i++){
            v[i]&=res1670::MODL-1;
            auto& b=L.x[i];
            if(!b.empty()&&v[i]>=b[i])lin(v,-int(v[i])/b[i],b,i);
        }
        return v;
    };

    // 0: singleton, 1: four-entry condition, 2: all other rows.
    auto kind=[](const Choice& a){
        vector<const Orbit*> active;
        for(auto p:a.first)if(p->cost[1])active.push_back(p);
        if(active.size()==1&&active[0]->rows.size()==1){
            auto&x=active[0]->rows[0];
            for(int g=0;g<8;g++){
                assert(abs(x[g].a)==8&&x[g].b==0);
                assert(x[g].a==x[0].a*(1-2*(g/2%2)));
            }
            return 0;
        }
        return shape(active)?1:2;
    };
    map<RowV,int> right;
    for(auto&a:options[1]){
        RowV v=y;
        lin(v,1,a.second);
        res1670::replace(v,-1);
        right[canonical(move(v))]|=1<<kind(a);
    }
    int answer=0;
    for(auto&b:options[0]){
        auto q=right.find(canonical(b.second));
        if(q!=right.end())answer|=q->second<<(3*kind(b));
        if(selected&&q!=right.end())selected->push_back(b.first);
    }
    return answer;
}
bool supported(const Regular& w,const span1791::Phases& phases,bool both=false){
    return !(classes5(w,phases,both)&~(2+16+128));
}
using Next=std::function<void(int,const Basis&,const Z&,int,transfer::Evaluator&,
        wjoint::Vacuum&,span1791::Phases&,bool,int)>;
void run(Next action){
    int count=0,left=0;set<int> orders, pairOrders;
    Vec<4> cut{},more{};
    squaremix1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(signs&8){
            const energy1791::Key profile={32,32,32,16,32,16,0,32,32,-32,0,-32};
            assert(energy1791::profile(z)==profile);
            eighth1791::verify(p);
            bool same=true;
            for(int i:{4,5})for(auto r:p[i].rows)
                for(auto&u:r->rows)if(abs(u[0].b)!=abs(u[2].b))same=false;
            bool b=supported(e.w,p);
            if(b||supported(e.w,p,true)){
                int s=z[gg::R+3],w=z[V+3];
                assert((signs&4)&&(!s||abs(s)==P/4)&&(!w||abs(w)==P/2));
                assert(s*w>=0&&(w||same));
                (b?cut:more)[(s?2:0)+(w?1:0)]++;
                if(s||w)return;
            }
            ++left;pairOrders.insert(j);
        }
        orders.insert(j);++count;
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert((cut==Vec<4>{24,52,20,12} && more==Vec<4>{0,0,4,8}));
    assert(left==30 && pairOrders.size()==8 && count==998 && orders.size()==29);
    cout<<"Fifth orbit";
    for(int a:cut)cout<<" "<<a;
    for(int a:more)cout<<" "<<a;
    cout<<" "<<left<<" "<<pairOrders.size()<<" "<<count<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_FIVEORBIT_EXTRA
int main(){
    wide::init();
    energy1791::read();
    fiveorbit1791::run([](auto&&...){});
}
#endif
