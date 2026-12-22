// Shared expectations on the two real characters, with the input of oct60quarter.
#define OCT60_QUARTER_EXTRA
#include "oct60quarter.cc"
namespace shared1791 {
using namespace gg;
namespace ts=twosupport1791;
using Row=ts::R;
using Cells=vector<Row>;
using Counts=vector<int>;

// Only a superset of possible residues is needed. The trace of y and
// its trace pairings must vanish modulo 32. The first check here is exact
// at this precision since all ordinary traces are even.
void units(const Basis&A){
    Basis B=gain::sum_order(A);
    vector<F> L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    set<int> codes;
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
    assert(codes==set<int>({120,128,263}));
}
bool ratios(const Cells& y){
    for(int g=1;g<8;g++){
        Ga s{-8,0},t{};
        for(auto &r:y){
            auto c=ts::rot(r);auto f=ratio(c[g],c[0]).red(16);
            s=s+f*(r[8]*r[8]);t=t+f*(r[8]*r[9]);
        }
        if(!s.zero(16)||!t.zero(16))return false;
    }
    return true;
}
// A necessary condition for one of the positions to meet induction at 5.
bool contact(const Cells& y){
    for(auto&r:y){
        if((r[0]*r[0]+r[1]*r[1])&1)continue;
        if(count(y.begin(),y.end(),r)==1&&
           (ts::change(r,1,-1)==r||ts::change(r,5,-1)==r))continue;
        return true;
    }
    return false;
}
template<class Action> void columns(const Shell&A,Action action){
    vector<ts::Pack> list;
    for(auto L:A.rows){
        set<Row> seen;
        for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++){
            if(!a&&!b)continue;
            Row r=ts::row(L->rows.front(),a,b);
            int h=r[0]*r[0]+r[1]*r[1];h&=-h;
            if((a&&h>=16*a*a)||(b&&h>=16*b*b))continue;
            set<Row> orb;
            for(int j=0;j<8;j++)orb.insert(ts::change(r,j,-1));
            if(!seen.insert(*orb.begin()).second)continue;
            ts::Pack p;
            for(auto&t:orb)p.add(t);
            if(p.n<=8&&below(p.cap,A.cost))list.push_back(p);
        }
    }
    auto visit=[&](auto&&self,ts::Pack& p,int j)->void{
        if(p.n==8){
            if(!p.mix&&!p.l.norm()&&!p.m.norm()&&ratios(p.cells)&&contact(p.cells))
                action(p.cells);
            return;
        }
        for(int k=j;k<int(list.size());k++)if(p.n+list[k].n<=8&&
                   below(list[k].cap,minus5(A.cost,p.cap))){
            ts::Pack q=p;
            for(auto&r:list[k].cells)q.add(r);
            self(self,q,k);
        }
    };
    ts::Pack p;visit(visit,p,0);
}
Row canonical(Row r){
    r[8]=r[9]=0;
    Row a=ts::change(r,0,-1);
    for(int i=1;i<8;i++)a=min(a,ts::change(r,i,-1));
    return a;
}

void verify(const Regular&w,const Z&z,const span1791::Phases&p){
    auto& A=p[0];int n=int(A.rows.size());
    map<Row,int> ids;
    Counts sizes(n);
    for(int i=0;i<n;i++){
        auto o=A.rows[i];
        sizes[i]=int(o->rows.size());
        auto key=canonical(ts::row(o->rows[0],0,0));
        assert(!ids.count(key));ids[key]=i;
    }
    auto cells=[&](const Cells&y){
        Counts c(n);
        for(auto r:y)c[ids.at(canonical(r))]++;
        for(int i=0;i<n;i++){assert(c[i]%sizes[i]==0);c[i]/=sizes[i];}
        return c;
    };
    set<Counts> U,W;
    columns(A,[&](const Cells&y){U.insert(cells(y));});
    ts::Basic test(w,z);
    test.gen(A.rows,[&](const ts::Pack& b){
        if(test.test(b))return;
        int t=ts::modes(b);
        if(t==2||t==3){
            auto c=cells(b.cells);
            for(int i=0;i<n;i++)if(c[i])assert(!A.rows[i]->cost[0]&&!A.rows[i]->cost[1]);
            W.insert(c);
        }
    });
    vector<vector<const Orbit*>> choices;
    fiveorbit1791::classes5(w,p,true,0,&choices);
    int trials=0;
    for(auto &a:choices){
        Counts cnt(n);
        for(auto o:a)cnt[ids.at(canonical(ts::row(o->rows[0],0,0)))]++;
        for(auto&b:W)for(auto&v:U){
            auto y=cnt;D5 r=A.cost;
            for(int i=0;i<n;i++){
                y[i]=max(y[i]+b[i],v[i]);
                for(int j=0;j<5;j++)r[j]-=y[i]*A.rows[i]->cost[j];
            }
            if(*min_element(r.begin(),r.end())<0)continue;
            assert(!r[0]&&!r[1]);
            ++trials;
            for(int i=0;i<n;i++){
                auto o=A.rows[i];
                if(!o->cost[2]||(o->rows[0][0].norm()&1))continue;
                int m=y[i];
                auto q=r;
                while(below(o->cost,q)){q=minus5(q,o->cost);m++;}
                assert(m*sizes[i]<4);
            }
        }
    }
    assert(choices.size()==627 && W.size()==9 && U.size()==38 && trials==28);
}
template<class Action>void run(Action action){
    int total=0,cut=0;set<int> orders;
    quarter1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(signs&8){
            assert(j==38);
            if(!cut)units(H);
            verify(e.w,z,p);++cut;
            return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(total==592&&cut==2&&orders.size()==28);
    cout<<"Shared total "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_SHARED_EXTRA
int main(){wide::init();energy1791::read();shared1791::run([](auto&&...){});}
#endif
