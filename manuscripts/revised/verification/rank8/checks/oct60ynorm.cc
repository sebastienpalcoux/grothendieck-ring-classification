// Contact of the second rotation with induction at three.
#define OCT60_DICHOTOMY_EXTRA
#include "oct60dichotomy.cc"

namespace ynorm1791{
using namespace gg;
namespace ts=twosupport1791;
using Phases=span1791::Phases;
using Row=ts::R;
using D=Vec<4>;
using gain::div;
int sum(const D&v){return v[0]+v[1]+v[2]+v[3];}
int sq(int x){return x*x;}
D parts(const D&v){
    return {sum(v),v[0]-v[1]+v[2]-v[3],v[0]-v[2],v[1]-v[3]};
}
bool action(const Row&c,int n){
    if(n==8)return true;
    for(int j=0;j<4;j++){
       int k=2*((j+2)%4);
       if(c[2*j]!=-c[k]||c[2*j+1]!=c[k+1])return false;
    }
    return true;
}

// The three coefficient arrays in the second parity.
struct Congruence {
    array<F,4> lhs,x,y;
};
using Parity=vector<Congruence>;
Parity parity(const Basis&H){
    Parity B;
    for(auto z:H)for(auto&g:G){
        auto a=expand(z,g);
        Congruence t;
        F b=expand(a*a,G[3]);
        for(int i=0;i<4;i++){
            t.lhs[i]=2*(expand(a,G[2*i])-expand(a,G[2*i+1]));
            assert(div(t.lhs[i],8));
            auto u=expand(b,G[2*i]),v=expand(b,G[2*i+1]);
            t.x[i]=s*(u+v);t.y[i]=u-v;
        }
        B.push_back(t);
    }
    return B;
}
F mult(const D&d,const array<F,4>&a){
    F v{};for(int i=0;i<4;i++)v=v+d[i]*a[i];return v;
}
using Key=vector<unsigned char>;
Key key(const D&d,const Parity&B){
    Key u;
    for(auto&t:B)for(int x:mult(d,t.lhs))u.push_back(x&63);
    return u;
}
Key rhs(const Row&c,const Parity&B){
    Key u;
    for(auto&t:B){
        F x=mult({c[0],c[2],c[4],c[6]},t.x);
        assert(div(x,32));
        F y=mult({c[1],c[3],c[5],c[7]},t.y);
        for(int z:x+y)u.push_back(z&63);
    }
    return u;
}
struct Item{
    int n,t,k;
    Row c;
    D r;
    const Orbit*o;
};
vector<Item> list(const Basis&H,const Shell&A){
    auto test=parity(H);
    map<Key,int> marks;
    map<Key,vector<D>> vals;
    auto code=[&](const D&d){
        return (d[0]&7)+8*(d[1]&7)+64*(d[2]&7)+512*(d[3]&7);
    };
    vector<Key> lookup(4096);
    for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++)for(int d=0;d<8;d++){
        D x={a,b,c,d};auto y=key(x,test);marks[y]|=1<<(sum(x)%4);lookup[code(x)]=move(y);
    }
    for(int a=-5;a<=5;a++)for(int b=-5;b<=5;b++)for(int c=-5;c<=5;c++)for(int d=-5;d<=5;d++){
        D x={a,b,c,d};
        if(sum(x)==4||sum(x)==-4)vals[lookup[code(x)]].push_back(x);
    }
    vector<Item> all;
    for(auto o:A.rows){
        auto t=ts::row(o->rows[0],0,0);
        // Every admissible row has sum of the four entries divisible by four.
        auto tag=rhs(t,test);assert(marks[tag]<=1);
        int d=0,y=t[0]*t[0]+t[1]*t[1];
        while(y%2==0){y/=2;d++;}
        int s=1<<(d/2);
        if(s>4)continue;
        D w=parts({t[1],t[3],t[5],t[7]});
        for(int n:{4,8}){
            int u=int(o->rows.size());if(u>n||!action(t,n))continue;
            assert(n%u==0);
            D5 cost=o->cost;for(auto&v:cost)v*=n/u;
            if(!below(cost,A.cost))continue;
            for(auto r:vals[tag]){
                bool ok=true;for(auto x:r)if(x%s)ok=false;
                if(!ok)continue;
                auto p=parts(r);
                int c=sq(p[2])+sq(p[3]);
                if(n==4&&c)continue;
                if(n*sq(p[1])>128||n*c>128)continue;
                if(n==8){
                    if(w[0]||(w[1]&&sq(p[1])==16)||((w[2]||w[3])&&c==16))continue;
                }
                all.push_back({n,d,u,t,r,o});
            }
        }
    }
    return all;
}
set<int> units(const Basis&A){
    Basis B=gain::sum_order(A);vector<F> L;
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
        for(auto z:ts::classes16(a)){
           if(z.code==510){assert(z.mode==4);assert(rem(pairing(a,s),32));}
           codes.insert(z.code);
        }
    };
    visit(visit,0,{});
    return codes;
}

void run(fiveorbit1791::Next action){
    int total=0,cut=0;set<int> orders;
    set<int>indices={34,37,40,41,44,46,58,64}, used;
    const energy1791::Key triple={32,32,24,24,24,0,0,32,32,-16,-16,-16};
    dichotomy1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==triple&&indices.count(j)){
            for(int k=2;k<5;k++)assert(!z[V+k]);
            if(used.insert(j).second)
                assert((units(H)==set<int>{120,128,129,262,263,510}));
            for(auto&x:list(H,p[0]))assert(x.t==0);
            assert(fiveorbit1791::classes5(e.w,p,true)==16);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Contact norm "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(used==indices&&cut==16&&total==172&&orders.size()==11);
}
}
#ifndef OCT60_YNORM_EXTRA
int main(){wide::init();energy1791::read();ynorm1791::run([](auto&&...){});}
#endif
