// The second and fourth columns in order 59. Input as in oct60twosupport.py.
#define OCT60_DOUBLEBUDGET_EXTRA
#include "oct60doublebudget.cc"

namespace contactcost1791 {
using namespace gg;
namespace sn=sixnorm1791;
namespace ts=twosupport1791;
namespace db=doublebudget1791;
namespace yn=ynorm1791;
namespace tr=transitive1791;
using Phases=span1791::Phases;
using C=sn::C;
using D=sn::D;
using Row=sn::Row;
using Rows=db::Rows;
using Counts=map<const Orbit*,int>;
using Item=yn::Item;
using M=contactpair1791::M;
using Pair=array<M,2>;
Pair sum2(Pair a,const Pair&b,int sign=1){
    for(int i=0;i<2;i++)a[i]=contactpair1791::add(a[i],b[i],sign);
    return a;
}
Pair moment(const F&a){
    Pair v;
    F t=inverse(a);
    for(int i=0;i<2;i++){
        auto r=expand(a,G[2+2*i])*t;
        v[i]={gain::reduce(r,16),gain::reduce(r*r,32)};
    }
    return v;
}
Pair orbit(Pair a,int g){
    Pair b=a;
    for(auto&[u,v]:b){u=expand(u,G[g]);v=expand(v,G[g]);}
    return sum2(a,b);
}
void units(const Basis&A,const wjoint::Vacuum&v){
    Basis B=gain::sum_order(A);
    vector<F> L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    set<int> codes;
    set<Pair> moving,fixed,contact,doubles;
    auto visit=[&](auto&&self,int i,F a)->void{
        if(i<8){
            for(int j=0;j<16;j+=D[i][i],a=a+D[i])self(self,i+1,a);
            return;
        }
        a=gain::reduce(a,16);
        if(residue(a)!=one||ts::projective(a,16)!=a||rem(pairing(a,one),32))return;
        bool minus=!a[0]&&!a[2]&&!a[4]&&!a[6];
        for(auto c:ts::classes16(a)){
            codes.insert(c.code);
            auto u=moment(a),x=orbit(u,1),z=orbit(u,4);
            moving.insert(x);doubles.insert(sum2(z,z));
            if(minus&&c.neg)fixed.insert(u);
            if(c.code==504||c.code==505||c.code==510){
                contact.insert(x);
                assert(!gain::div(a+expand(a,G[5]),8));
                F w=a-expand(a,G[1]);
                assert(rem(pairing(a,s),32)||!gain::div(w-expand(w,G[4]),8));
            }
        }
    };
    visit(visit,0,{});
    assert((codes==set<int>{120,126,127,128,129,134,135,256,257,262,263,504,505,510}));
    set<Pair> target;
    for(auto&q:v.q){
       auto b=moment(q),d=b;
       for(auto&[u,v]:d){u=(-8)*u;v=8*v;}
       auto r=sum2(d,orbit(b,1),-1);
       for(auto&t:contact)target.insert(sum2(r,t,-1));
    }
    for(auto&r:target)assert(!doubles.count(r));
    set<Pair> rest=moving;
    for(auto&a:fixed)for(auto&b:fixed)rest.insert(sum2(a,b));
    for(auto&r:target)for(auto&a:moving)assert(!rest.count(sum2(r,a,-1)));
    assert(contact.size()==12&&fixed.size()==256&&moving.size()==32&&target.size()==12);
}

// Collect all possible regular orbits supporting Y at twelve.
vector<Item> contacts(const Basis&H,const Phases&p){
    vector<Item> choices;
    tr::primitive(p);
    for(auto x:yn::list(H,p[0])){
        if(x.o->cost[1]||!tr::bessel(x,p[0]))continue;
        if(x.t==0){
           if(x.n==4)continue;
           D a=yn::parts(x.r);if(a[2]*a[2]+a[3]*a[3]==16)continue;
        }
        assert(x.n==8);
        if(x.t==4){
            assert(tr::real(x)&&db::ss(x.r)==16);
            continue;
        }
        choices.push_back(x);
    }
    return choices;
}
void shorten(Phases&p,const Basis&H,bool regular=false){
    auto b=sn::squares(H);
    for(int k=0;k<6;k++){
        auto&v=p[k].rows;
        v.erase(remove_if(v.begin(),v.end(),[&](auto o){
            return (k>=2&&!sn::even(*o,b))||(regular&&!db::regular(db::row(o)));
        }),v.end());
    }
}

// Working modulo 256, primitive phase contributions and their
// required matches with the second rotation on phase one.
using Key=array<uint8_t,64>;
Key sum(Key a,const Key&b){
    for(int i=0;i<64;i++)a[i]+=b[i];
    return a;
}
void entry(Key&z,const Row&r,bool primitive){
    auto f=res1670::ratios(ts::rot(r.first));int k=0;
    for(int h=0;h<8;h+=2){
       int t=primitive?res1670::gx(f[h],f[h]).a:16*f[h].a;
       t&=255;
       for(int x:r.second)for(int y:r.second)z[k++]+=x*y*t;
    }
}
set<Key> primitive(const Phases&p){
    assert(p[4].cost==p[5].cost);
    using Cell=pair<D5,Key>;
    set<Cell> entries;
    for(int h:{4,5})for(auto o:p[h].rows){
        Key k{};
        for(auto&u:o->rows){
            D d={u[0].b,u[2].b,u[4].b,u[6].b};
            entry(k,{ts::row(u,0,0),d},true);
        }
        entries.insert({o->cost,k});
    }
    vector<Cell> cells(entries.begin(),entries.end());
    set<Key> single,all;
    auto visit=[&](auto&&self,int i,D5 q,Key z)->void{
        if(q==D5{}){single.insert(z);return;}
        for(int j=i;j<int(cells.size());j++){
           auto&[cost,k]=cells[j];
           if(below(cost,q))self(self,j,minus5(q,cost),sum(z,k));
        }
    };
    visit(visit,0,p[4].cost,{});
    vector<Key> v(single.begin(),single.end());
    auto join=[&](auto&&self,int i,int m,Key z)->void{
        if(!m){
            for(auto a:z)if(a%128)return;
            all.insert(z);return;
        }
        for(int j=i;j<int(v.size());j++)self(self,j,m-1,sum(z,v[j]));
    };
    join(join,0,4,{});
    return all;
}
using Dot=Vec<7>;
struct UData{
    D5 cost{};
    Dot dot{};
    Key k{};
    const Orbit*o=nullptr;
    int n=0;
    void add(const Row&r){
        auto&[c,d]=r;
        auto q=ts::cost(c);
        for(int i=0;i<5;i++)cost[i]+=q[i];
        for(int i=0;i<3;i++)dot[i]+=d[0]*d[i];
        for(int i=0;i<4;i++)dot[3+i]+=d[0]*c[2*i+1];
        entry(k,r,false);n++;
    }
};
UData combine(UData a,const UData&b){
    for(int i=0;i<7;i++)a.dot[i]+=b.dot[i];
    for(int i=0;i<5;i++)a.cost[i]+=b.cost[i];
    a.k=sum(a.k,b.k);
    return a;
}
struct UChoice{
    const Orbit*K;
    bool both;
    Counts extra;
    bool operator<(const UChoice&b)const{
        return tie(K,both,extra)<tie(b.K,b.both,b.extra);
    }
};
set<UChoice> second(const Basis&H,const Phases&p,const vector<Item>&first){
    auto parity=yn::parity(H);
    auto cap=p[0].cost;
    auto keys=primitive(p);
    map<yn::Key,vector<D>> cells;
    for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++)for(int c=-2;c<=2;c++){
       int d=-a-b-c;
       if(abs(d)>2||!(a||b||c))continue;
       cells[yn::key({2*a,2*b,2*c,2*d},parity)].push_back({a,b,c,d});
    }
    vector<UData> opt;
    map<Dot,vector<int>> index;
    for(auto o:p[0].rows){
        C c=db::row(o);int m=o->rows[0][0].norm();
        for(auto&d:cells[yn::rhs(c,parity)]){
            bool good=true;
            for(int x:d)if(x&&m%(16*x*x)==0)good=false;
            if(!good)continue;
            Row r{c,d};set<Row> orbit;
            for(int g=0;g<8;g++){
                auto z=sn::translate(r,g);
                if(z.first==c&&z.second<d){good=false;break;}
                orbit.insert(z);
            }
            if(!good)continue;
            UData t;t.o=o;
            for(auto&v:orbit)t.add(v);
            if(t.dot[0]>4||!below(t.cost,cap))continue;
            index[t.dot].push_back(opt.size());
            opt.push_back(t);
        }
    }
    set<UChoice> out;
    for(auto&x:first){
        D d=x.r;bool good=true;
        for(int&t:d){if(t%2)good=false;t/=2;}
        if(!good)continue;
        Row r{x.c,d};
        UData z;
        for(int g=0;g<8;g++)z.add(sn::translate(r,g));
        assert(z.dot[0]>=4);
        vector<int> ids;
        auto accept=[&](const UData&t){
            if(!keys.count(t.k))return;
            UChoice u{x.o,abs(yn::parts(x.r)[1])==4,{}};
            for(int i:ids)u.extra[opt[i].o]+=opt[i].n;
            out.insert(u);
        };
        auto visit=[&](auto&&self,int i,UData a)->void{
            if(!below(a.cost,cap))return;
            auto delta=a.dot;for(int&v:delta)v=-v;delta[0]+=8;
            if(delta[0]<=0){if(delta==Dot{})accept(a);return;}
            auto q=index.find(delta);
            if(q!=index.end())for(int j:q->second)if(j>=i){
                auto t=combine(a,opt[j]);if(!below(t.cost,cap))continue;
                ids.push_back(j);accept(t);ids.pop_back();
            }
            for(int j=i;j<int(opt.size());j++)if(opt[j].dot[0]<delta[0]){
                ids.push_back(j);self(self,j,combine(a,opt[j]));ids.pop_back();
            }
        };
        visit(visit,0,z);
    }
    return out;
}

void exclude(db::Search&a){
   vector<const db::Menu*> original=a.opts;
   for(int h=0;h<int(original.size());h++){
       db::Menu v;
       for(auto&t:*original[h])if(t.contact)v.push_back(t);
       if(v.empty())continue;
       a.opts=original;
       a.opts[h]=&v;
       a.exclude();
   }
}

int longer(const Basis&H,const Regular&w,Phases p,const vector<Item>&first){
    shorten(p,H,true);
    db::parity(H,p[0],true);
    set<const Orbit*> special;
    for(auto&k:first)if(db::regular(k.c))special.insert(k.o);
    vector<Rows> sel;
    assert(fiveorbit1791::classes5(w,p,true,0,&sel)==16);
    db::Search a;a.weak=true;
    a.init(ts::row(w.a[0],0,0));
    int tests=0;
    for(auto r:sel){
        auto cost=p[0].cost;
        for(auto o:r)cost=minus5(cost,o->cost);
        auto rec=[&](auto&&self,int i,D5 cap)->void{
            if(cap==D5{}){
                Counts m;
                for(auto o:r)m[o]+=o->rows.size();
                for(auto K:special)if(m[K]>=8){
                   ++tests;m[K]-=8;
                   a.opts.clear();
                   a.opts.push_back(&a.get(db::row(K),8,true));
                   for(auto [o,n]:m)while(n){
                       int t=min(8,n);
                       a.opts.push_back(&a.get(db::row(o),t));n-=t;
                   }
                   exclude(a);
                   m[K]+=8;
                }
                return;
            }
            for(int h=i;h<int(p[0].rows.size());h++){
                auto o=p[0].rows[h];
                if(!below(o->cost,cap))continue;
                r.push_back(o);self(self,h,minus5(cap,o->cost));r.pop_back();
            }
        };
        rec(rec,0,cost);
    }
    return tests;
}
D parts(C c){
    return yn::parts({c[1],c[3],c[5],c[7]});
}
using DChoice=pair<Counts,Vec<2>>;
set<DChoice> fourth(const Regular&w,const Shell&p){
    sn::Search a(w,p);
    map<C,const Orbit*> owner;
    for(auto o:p.rows)for(int g=0;g<8;g++)
        owner[sn::translate({db::row(o),{}},g).first]=o;
    set<DChoice> choices;
    a.inspect([&](const Vec<6>&ls){
        auto cap=p.cost;
        Counts ct;
        map<int,int> size;
        bool units=true;
        for(int h:ls)if(h>=0){
            auto&o=a.options[h];
            cap=minus5(cap,o.cost);
            size[h]+=o.rows.size();
            for(auto&[c,d]:o.rows){ct[owner.at(c)]++;units&=db::odd(c);}
        }
        if(cap[1]==p.cost[1]&&cap[2]+cap[4]<64)return;
        for(auto [id,m]:size){
            auto&[c,d]=a.options[id].rows[0];
            if(!yn::sum(d))continue;
            if(m<8&&!(m>=4&&!db::odd(c)&&yn::action(c,4)&&d[2]==d[0]&&d[3]==d[1]))continue;
            assert(m>=8&&db::odd(c)&&db::ss(d)==1);
            map<int,int> rest=size;
            rest[id]-=8;
            bool fixed=true,twice=true;
            int n2=0;
            for(auto [h,n]:rest)if(n){
                auto&r=a.options[h].rows;
                assert(n%r.size()==0);
                for(auto&[b,v]:r){
                    for(int j=0;j<4;j++)fixed&=!b[2*j];
                    if(!units){
                        assert(n<8);
                        assert(n<4||db::odd(b)||!yn::action(b,4)||v[0]!=v[2]||v[1]!=v[3]);
                    }
                    int u=v[0]*(v[0]-v[2]);
                    if(!u)continue;
                    if(u!=2||r.size()!=4||n!=4||
                       sn::translate({b,v},4)==sn::translate({b,v},0))twice=false;
                    n2+=n/int(r.size());
                }
            }
            if(units&&(!fixed||(twice&&n2==2)))continue;
            auto y=parts(c);
            choices.insert({ct,{abs(y[0]),abs(y[1])}});
        }
    });
    return choices;
}
Counts merge(Counts a,const Counts&b){
    for(auto [o,n]:b)a[o]=max(a[o],n);
    return a;
}
bool fits(const Counts&a,D5 cap){
    for(auto [o,n]:a){
       assert(n%o->rows.size()==0);
       for(int j=0;j<5;j++)cap[j]-=(n/int(o->rows.size()))*o->cost[j];
    }
    for(auto x:cap)if(x<0)return false;
    return true;
}
struct Fill{
    const Shell&p;
    vector<Counts> sel;
    map<Counts,set<Counts>> cache;
    Fill(const Regular&w,const Phases&q):p(q[0]){
        vector<Rows> solutions;
        assert(fiveorbit1791::classes5(w,q,true,0,&solutions)==16);
        for(auto&r:solutions){
            Counts m;
            for(auto o:r)m[o]+=o->rows.size();
            sel.push_back(m);
        }
    }
    const set<Counts>& complete(const Counts&a){
        auto [it,b]=cache.try_emplace(a);
        auto&out=it->second;
        if(!b||!fits(a,p.cost))return out;
        for(auto&s:sel){
            auto ct=merge(a,s);
            if(!fits(ct,p.cost))continue;
            D5 cap=p.cost;
            for(auto [o,n]:ct)for(int j=0;j<5;j++)
                cap[j]-=(n/int(o->rows.size()))*o->cost[j];
            auto visit=[&](auto&&self,int i,D5 u)->void{
                if(u==D5{}){out.insert(ct);return;}
                for(int j=i;j<int(p.rows.size());j++){
                    auto o=p.rows[j];
                    if(!below(o->cost,u))continue;
                    ct[o]+=o->rows.size();
                    self(self,j,minus5(u,o->cost));
                    if(!(ct[o]-=o->rows.size()))ct.erase(o);
                }
            };
            visit(visit,0,cap);
        }
        return out;
    }
};
// Test possible additional contacts of the columns X at three.
void test(const Basis&H,const Regular&w,Phases p){
    shorten(p,H);
    Fill fill(w,p);
    auto first=contacts(H,p);
    int n=longer(H,w,p,first);
    auto sparse=second(H,p,first);
    auto cols=fourth(w,p[0]);
    D d=parts(ts::row(w.a[0],0,0));
    int m=0,h=0,gaps=0;
    set<Counts> used;
    for(auto&[ct,dp]:cols){
        if(fill.complete(ct).empty())continue;
        ++m;
        for(auto&u:sparse){
            auto req=merge(ct,u.extra);
            req[u.K]+=8;
            for(auto&v:fill.complete(req)){
                int least=999;
                bool sixty=false;
                for(auto [o,z]:v){
                    int r=z-(u.K==o?8:0);
                    auto it=ct.find(o);if(it!=ct.end())r-=it->second;
                    C b=db::row(o);int k=(!db::odd(b)&&yn::action(b,4))?4:8;
                    if(r<k)continue;
                    auto x=parts(b);
                    if(x[0])least=min(least,k*x[0]*x[0]);
                    if(x[1])sixty=true;
                }
                if(least==999)continue;
                if(u.both&&(d[1]||dp[1])&&!sixty)continue;
                ++h;
                used.insert(v);
                if(!u.both||abs(d[0])!=4||dp[0]!=4||least!=128)++gaps;
            }
        }
    }
    assert(!gaps);
    if(!d[0]){
        assert(!h);
        if(!d[2]&&!d[3]){
            assert(n==324&&sparse.size()==581&&m==18);
        }else assert(n==18&&sparse.size()==138&&m==8);
    }else assert(n==16&&sparse.size()==140&&m==8&&used.size()==16);
}
template<class Action>void run(Action action){
    int total=0,cut=0;set<int> orders;
    const energy1791::Key triple={32,32,24,24,24,0,0,32,32,-16,-16,-16};
    db::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==triple&&j==59&&(!z[R+2]||z[R+3])){
            for(int k=2;k<5;k++)assert(!z[V+k]);
            assert(abs(z[R+2])+abs(z[R+4])==P/4);
            assert(z[R+3]==0||abs(z[R+3])==P/4);
            if(!cut)units(H,v);
            test(H,e.w,p);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Contact cost "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==10&&total==138&&orders.size()==9);
}
}
#ifndef OCT60_CONTACTCOST_EXTRA
int main(){wide::init();energy1791::read();contactcost1791::run([](auto&&...){});}
#endif
