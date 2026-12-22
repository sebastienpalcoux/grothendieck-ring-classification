// Last two conductor-60 tuples. Input as in oct60twosupport.py.
#define OCT60_SPLIT_EXTRA
#include "oct60split.cc"

namespace unitary1791 {
using namespace contactcost1791;
using Tally=contactcost1791::Counts;

// Repeat the joint completion in order 59. Besides the lower bound on
// the extra cost at twelve, record an upper bound using all copies.
set<DChoice> completions(const Regular&w,const Basis&H,const Phases&p,
                         set<Tally>&used){
    Fill fill(w,p);
    auto first=contacts(H,p);
    assert(longer(H,w,p,first)==312);
    auto sparse=second(H,p,first);
    auto cols=fourth(w,p[0]);
    assert(sparse.size()==583&&cols.size()==18);
    D d=parts(ts::row(w.a[0],0,0));
    assert(abs(d[0])==4&&!d[1]&&!d[2]&&!d[3]);
    int m=0,n=0;
    set<DChoice> good;
    for(auto&[ct,dp]:cols){
        if(fill.complete(ct).empty())continue;
        ++m;
        for(auto&u:sparse){
            auto req=merge(ct,u.extra);
            req[u.K]+=8;
            for(auto&v:fill.complete(req)){
                int least=999,total=0;
                bool sixty=false;
                for(auto [o,z]:v){
                    int r=z-(u.K==o?8:0);
                    auto it=ct.find(o);if(it!=ct.end())r-=it->second;
                    C b=db::row(o);int k=(!db::odd(b)&&yn::action(b,4))?4:8;
                    if(r<k)continue;
                    auto x=parts(b);
                    int cost=k*x[0]*x[0];
                    if(cost)least=min(least,cost);
                    total+=(r/k)*cost;
                    if(x[1])sixty=true;
                }
                if(least==999)continue;
                if(u.both&&(d[1]||dp[1])&&!sixty)continue;
                assert(u.both&&!dp[1]&&least==128&&total==128);
                used.insert(v);
                if(dp[0]){assert(dp[0]==4);++n;}
                else good.insert({ct,dp});
            }
        }
    }
    assert(m==18&&used.size()==38&&n==17);
    return good;
}

// Keep the rows at five on phase minus one.
void shapes(const Regular&w,const Phases&p,const set<Tally>&used){
    set<Tally> low;
    for(auto&r:used){
        Tally t;
        for(auto [o,m]:r)if(o->cost[0]||o->cost[1])t[o]=m;
        low.insert(t);
    }
    auto sols=split1791::joint(w,p);
    assert(sols.size()==10156);
    int single=0,pairs=0;
    for(auto&o:sols){
        Tally a;
        for(auto v:o.first)a[v]+=v->rows.size();
        if(!low.count(a))continue;
        int size=0;
        for(auto v:o.second)if(v->cost[1]){
            auto b=db::row(v);
            for(int j=0;j<4;j++)assert(b[2*j]==4-8*(j%2));
            auto x=parts(b);
            int k=v->rows.size();
            if(k==2)assert(!x[0]&&!x[2]&&!x[3]&&abs(x[1])%16);
            else assert(k==4&&abs(x[0])==8&&abs(x[1])==4&&!x[2]&&!x[3]);
            ++size;
        }
        if(size==1)++single;
        else {assert(size==2);++pairs;}
    }
    assert(single==45&&pairs==122);
}

// Restore the four columns of the involution for each surviving multiset.
int orbits(const Regular&w,const Shell&p,const set<DChoice>&good){
    sn::Search a(w,p);
    map<C,const Orbit*> owner;
    for(auto o:p.rows)for(int g=0;g<8;g++)
        owner[sn::translate({db::row(o),{}},g).first]=o;
    int kept=0;
    a.inspect([&](const Vec<6>&ls){
        Tally ct;
        map<int,int> size;
        bool units=true;
        for(int h:ls)if(h>=0){
            auto&o=a.options[h];
            size[h]+=o.rows.size();
            for(auto&[c,d]:o.rows){ct[owner.at(c)]++;units&=db::odd(c);}
        }
        if(!good.count({ct,{0,0}}))return;
        for(auto [id,m]:size)if(m>=8){
            auto&[c,d]=a.options[id].rows[0];
            if(!yn::sum(d))continue;
            auto y=parts(c);if(y[0]||y[1])continue;
            assert(units&&db::ss(d)==1);
            ++kept;
            auto rest=size;
            rest[id]-=8;
            set<Row> other;
            for(auto [k,n]:rest)if(n){
                auto&r=a.options[k].rows;
                assert(n==4&&r.size()==4);
                for(auto&[b,v]:r){
                    assert(!(b[0]||b[2]||b[4]||b[6]));
                    assert(db::ss(v)==1);
                    other.insert({b,v});
                }
            }
            assert(other.size()==16);
        }
    });
    return kept;
}
void check(){
    int total=0;
    split1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        const energy1791::Key profile={32,32,24,24,24,0,0,32,32,-16,-16,-16};
        assert(energy1791::profile(z)==profile&&j==59&&abs(z[R+2])==P/4);
        for(int k=2;k<5;k++)assert(!z[V+k]&&(k==2||!z[R+k]));
        if(!total)units(H,v);
        auto q=p;
        shorten(q,H);
        set<Tally> used;
        auto good=completions(e.w,H,q,used);
        shapes(e.w,q,used);
        assert(orbits(e.w,q[0],good)==24);
        ++total;
    });
    assert(total==2);
    cout<<"Final orbits 312 583 18 38 17 10156 122 45 24 "<<total<<" 0"<<endl;
}
}
#ifndef OCT60_UNITARY_EXTRA
int main(){wide::init();energy1791::read();unitary1791::check();}
#endif
