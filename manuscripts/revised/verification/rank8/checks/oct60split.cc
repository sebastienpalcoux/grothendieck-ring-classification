// A matrix element with the odd Weyl factor retained, conductor 60.
#define OCT60_INDICATOR_EXTRA
#include "oct60indicator.cc"

namespace split1791 {
using namespace gg;
namespace yn=ynorm1791;
namespace fo=fiveorbit1791;
namespace ts=twosupport1791;
namespace db=doublebudget1791;
namespace rr=res1670;
using rr::RowV;
using rr::lin;
using rr::Lattice;
using Phases=span1791::Phases;
using Counts=contactcost1791::Counts;
using List=vector<const Orbit*>;
using Pair=pair<List,List>;

// Retain both components of a match in classes5.
vector<Pair> joint(const Regular&w,const Phases&phases){
    RowV y=res1670::moment(res1670::indrows(w),w,true);
    int D=y.size();y.resize(D+35);
    res1670::Lattice L(D+35);
    vector<fo::Choice> options[2];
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
            if(!p->cost[1]&&!p->cost[0])L.test(move(x));
            else {assert(l<2);list.emplace_back(p,move(x));}
        }
        if(l>=2)continue;
        fo::Choice u;u.second.resize(D+35);
        auto visit=[&](auto&& self,D5 cap,int j)->void{
            if(!cap[1]&&!cap[0]){options[l].push_back(u);return;}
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

    map<RowV,vector<List>> right;
    for(auto&a:options[1]){
        RowV v=y;
        lin(v,1,a.second);
        rr::replace(v,-1);
        right[canonical(move(v))].push_back(a.first);
    }
    vector<Pair> out;
    for(auto&b:options[0]){
        auto q=right.find(canonical(b.second));
        if(q!=right.end())for(auto&c:q->second)out.push_back({b.first,c});
    }
    return out;
}

// One vector of sixteen integral coordinates per pair of induction columns.
// The auxiliary coordinates impose the trace and stabilizer equations.
struct Mixed{
    const Regular&w;
    Basis sum;
    vector<F> iq;
    Mixed(const Regular&w_,const Basis&H,const vector<F>&q):w(w_),sum(gain::sum_order(H)){
        vector<F> cols;
        for(int i=0;i<8;i++)cols.push_back(mon(i,16));
        for(auto&u:q)cols.push_back(u-q[0]);
        for(auto&u:hnf(cols))iq.push_back(u);
        iq.push_back(q[0]);
    }
    static void emit(RowV&v,int start,const Gs&c,F x){
        auto f=rr::ratios(c)[2];
        F a=f.a*x+f.b*(s*x),b=2*f.b*x;
        for(int i=0;i<2;i++){
            assert(c[2*i].a%4==0);
            int t=32*(c[2*i].a/4);
            for(int l=0;l<8;l++){
                v[start+16*i+l]+=t*a[l];
                v[start+16*i+8+l]+=t*b[l];
            }
        }
    }
    bool possible(const Pair&p)const{
        map<const Orbit*,int> count;
        for(auto u:p.first)++count[u];
        for(auto u:p.second)++count[u];
        int m=0;
        for(auto [u,n]:count)m+=9+8*(8/int(u->rows.size())-1);
        int D=m+32,pos=0;
        Lattice sys(D);
        RowV target(D);
        for(auto [u,n]:count){
            const auto&c=u->rows.front();
            int h=c[0].norm()&-c[0].norm();assert(h==1||h==4);
            int scale=h==1?1:2;
            map<ts::R,int> trans;vector<pair<int,int>> stab;
            for(int g=0;g<8;g++){
                Gs d,f;
                for(int i=0;i<8;i++){
                    d[i]=c[dd[i][g]];
                    f[i]=d[i]*(-1);
                }
                auto a=ts::row(d,0,0),b=ts::row(f,0,0),r=ts::row(c,0,0);
                if(g&&(a==r||b==r))stab.emplace_back(g,a==r?1:-1);
                if(!trans.count(a)&&!trans.count(b))trans.emplace(a,g);
            }
            assert(trans.size()==u->rows.size());
            for(int k=-1;k<8;k++){
                F x=k<0?n*scale*one:scale*(pi*mon(k));
                RowV v(D);
                int i=pos;
                v[i++]=dot(x,tr);
                for(auto&b:sum)v[i++]=128*pairing(x,b);
                for(auto [g,t]:stab)for(int a:expand(x,G[g])-t*x)v[i++]=a;
                for(auto& [a,g]:trans)emit(v,m,ts::rot(a),expand(x,G[g]));
                if(k<0)lin(target,1,v);
                else sys.test(move(v));
                if(k==7)pos=i;
            }
        }
        assert(pos==m);
        for(int k=0;k<int(iq.size());k++){
            RowV v(D);
            for(int g=0;g<8;g++){
                Gs c;
                for(int l=0;l<8;l++)c[l]=w.a[0][dd[l][g]];
                emit(v,m,c,expand(iq[k],G[g]));
            }
            if(k+1==int(iq.size()))lin(target,1,v);
            else sys.test(move(v));
        }
        return sys.test(move(target),true);
    }
};
// Test the possible sizes of an orbit and its signed ratios.
void signs(const Basis&H,const vector<F>&q){
    using namespace ts;
    Local b;b.init(38,H,q,true);
    assert(b.main==set<int>{263});
    assert(b.target[5]==mon(0,20));
    Basis B=gain::sum_order(H);
    vector<F> fixed[3]={{mon(1),mon(3),mon(5),mon(7)},
            {2*phi-one,s,s*phi},{s,s*gain::Y,s*powr(gain::Y,2),s*powr(gain::Y,3)}};
    set<Moments> tau,five;
    for(int h=0;h<3;h++){
        for(int d=0;d<(1<<(4*fixed[h].size()));d++){
            F z{};
            for(int t=0;t<int(fixed[h].size());t++)z=z+((d>>(4*t))&15)*fixed[h][t];
            z=reduce(z,16);
            if(residue(z)!=one||projective(z,16)!=z||!::test(B,z,32))continue;
            auto list=classes16(z);
            if(list.empty())continue;
            auto r=inverse(z);Moments a{};
            for(int g=0;g<8;g++){
                F f=expand(z,G[g])*r;
                for(int k=0;k<2;k++,f=f*f)a[g*2+k]=reduce(f+expand(f,G[h?1:4]),k?32:16);
            }
            for(auto v:list){
                if(h==0&&v.code==263)tau.insert(a);
                if(h==1&&v.code==128)five.insert(a);
                if(h==2&&v.code==128)assert(combine(a,a)!=b.target);
            }
        }
    }
    for(auto&a:tau)assert(!five.count(combine(b.target,a,-1)));
}
// On phase one, a contact of the second column at twelve fills its norm.
void second(const Basis&H,const Shell&sh){
    auto check=yn::parity(H);
    assert(sh.cost[2]==128&&sh.cost[4]==256);
    for(auto o:sh.rows){
        auto c=db::row(o);
        int t=c[0]*c[0]+c[1]*c[1],d=0;
        assert(t);
        while(t%2==0){++d;t/=2;}
        if(!d)continue;
        assert(d>=2);
        int f=1<<(d/2),k=o->rows.size();
        if(f>4)continue;
        auto tag=yn::rhs(c,check);
        for(int m:{4,8})if(k<=m&&yn::action(c,m)){
            assert(m%k==0);
            auto cost=o->cost;
            for(int&x:cost)x*=m/k;
            if(!below(cost,sh.cost))continue;
            for(int a=-4;a<=4;a+=f)for(int b=-4;b<=4;b+=f){
                if(!(a+b))continue;
                if(m*(a+b)*(a+b)>64||m*(a-b)*(a-b)>64)continue;
                if(yn::key({a,b,a,b},check)!=tag)continue;
                assert(m==4&&abs(a+b)==4);
            }
        }
    }
}
using Totals=Vec<7>;
Totals testpair(const Basis&H,const Regular&w,const vector<F>&q,Phases p){
    contactcost1791::shorten(p,H);
    second(H,p[0]);
    Mixed mix(w,H,q);
    auto opts=joint(w,p);
    Totals n{};n[0]=opts.size();
    for(auto&op:opts)if(mix.possible(op)){
        n[1]++;
        Counts c;
        D5 budget=p[0].cost;
        for(auto o:op.first){
            c[o]+=int(o->rows.size());
            budget=minus5(budget,o->cost);
        }
        auto&rows=p[0].rows;
        auto visit=[&](auto&&self,int j,D5 r)->void{
            if(r==D5{}){
                n[2]++;
                Vec<3> pattern{};
                for(auto [o,count]:c)if(o->cost[2]&&!db::odd(db::row(o)))return;
                n[3]++;
                int charge=project1791::contacts(c).second;
                if(charge<=128)return;
                List active;
                for(auto o:op.second)if(o->cost[1])active.push_back(o);
                if(fo::shape(active)){
                    ++n[4];return;
                }
                for(auto [o,count]:c)if(o->cost[2]){
                    auto a=db::row(o);
                    assert(a[1]==1&&a[3]==1&&a[5]==1&&a[7]==1);
                    int k=-1;
                    if(!a[0]&&!a[2]&&!a[4]&&!a[6])k=0;
                    if(a[0]==4&&!a[2]&&a[4]==-4&&!a[6])k=1;
                    if(a[0]==4&&a[2]==-4&&a[4]==4&&a[6]==-4)k=2;
                    assert(k>=0);
                    pattern[k]+=count;
                }
                if(pattern==Vec<3>{4,0,4}){
                    assert(charge==256);
                    ++n[5];return;
                }
                assert((pattern==Vec<3>{0,8,0}));
                ++n[6];return;
            }
            for(int k=j;k<int(rows.size());k++){
                auto o=rows[k];if(!below(o->cost,r))continue;
                c[o]+=int(o->rows.size());
                self(self,k,minus5(r,o->cost));
                if(!(c[o]-=int(o->rows.size())))c.erase(o);
            }
        };
        visit(visit,0,budget);
    }
    return n;
}
void run(fo::Next action){
    int total=0,cut=0;set<int> orders;
    const Totals stats={219,104,336,286,34,9,33};
    indicator1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int code){
        if(j==38){
            assert(energy1791::profile(z)==(energy1791::Key{32,32,16,32,16,16,0,32,32,0,-32,0}));
            assert(abs(z[R+2])==P/4&&!z[R+3]&&!z[R+4]&&!z[V+2]&&!z[V+3]&&!z[V+4]);
            assert((yn::units(H)==set<int>{120,128,263}));
            signs(H,v.q);
            assert(testpair(H,e.w,v.q,p)==stats);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,code);
    });
    assert(total==2&&orders.size()==1&&cut==2);
    cout<<"Split support";
    for(int a:stats)cout<<" "<<a;
    cout<<" "<<cut<<" "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_SPLIT_EXTRA
int main(){wide::init();energy1791::read();split1791::run([](auto&&...){});}
#endif
