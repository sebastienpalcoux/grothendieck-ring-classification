// Signed support of the last dyadic involution. Same input as oct60energy.cc.
#define OCT60_DIRECTION_EXTRA
#include "oct60direction.cc"
namespace contact1791 {
using namespace gg;
using gain::reduce;
using gain::div;
using gain::rho;
using gain::plus;

F proj(F a){return plus(a-expand(a,G[1]));}
set<F> possible;
void prepare(){
    // Restore the two mixed signatures constant on the two H-cosets.
    // The other signatures are already covered by the gain calculation.
    for(auto b:{::U.at(1670)*phi,::U.at(1791)*(phi-one)}){
        F v=gain::at_one(b);
        for(auto a:lifts[1])for(auto c:lifts[2])for(auto d:lifts[3]){
            F x=v*a*c*d;
            if(!rem(dot(x,tr),32))possible.insert(reduce(x,16));
        }
    }
}
bool misses(const Basis&H,const wjoint::Vacuum&v){
    auto B=gain::sum_order(H);
    // Test membership in the trace lattice modulo eight.
    vector<F> M;
    for(int i=0;i<8;i++)M.push_back(mon(i));
    gain::restrict_to(M,B,32);
    for(int i=0;i<8;i++)M.push_back(mon(i,8));
    auto L=hnf(M);
    set<F> vals;
    for(auto q:v.q)for(int d=1;d<16;d+=2)vals.insert(reduce(d*proj(q),16));
    for(auto a:gain::classes)if(contains(L,a)){
        assert(!div(a+rho(a),8));
        assert(!vals.count(reduce(proj(a),16)));
    }
    vals.clear();
    for(auto q:v.q)for(int d=1;d<32;d+=2)vals.insert(reduce(d*proj(q),32));
    for(auto a:possible){
        bool ok=true;
        for(auto b:B)if(rem(pairing(a,b),32))ok=false;
        if(ok&&vals.count(reduce(proj(a),32)))return false;
    }
    return true;
}

// Off-induction orbits under H, with signs chosen to give a=+1.
using Row=Vec<8>;
struct Part {
    vector<Row> rows;
    D5 cost{};
    bool even=false;
    Row sum{};
    void add(const Row&x){
        int k=x[0]-x[2]+x[4]-x[6], l=x[1]+x[3]+x[5]+x[7];
        int m=x[1]-x[3]+x[5]-x[7];
        auto sq=[](int n){return n*n;};
        cost[0]+=sq(x[0]-x[4])+sq(x[2]-x[6]);
        cost[1]+=sq(k);cost[2]+=sq(l);
        cost[3]+=sq(x[1]-x[5])+sq(x[3]-x[7]);
        cost[4]+=sq(m);
        if((x[0]+x[1])%2==0)even=true;
        for(int i=0;i<8;i++)sum[i]+=x[i];
        rows.push_back(x);
    }
};
Gs normalize(Gs v){
    Ga c=v[0];
    for(auto&t:v)t=ratio(t,c);
    return v;
}
bool passes(const Regular&w,const vector<Row>&rows){
    vector<Gs> val;
    for(auto&x:rows){
        Gs c;
        for(int i=0;i<8;i+=2){
            c[i]={x[i],x[i+1]};c[i+1]=c[i].inv();
        }
        val.push_back(normalize(c));
    }
    for(int h:{0,1,4,5}){
        Gs c;
        for(int i=0;i<8;i++)c[i]=w.a[0][dd[i][h]];
        val.push_back(normalize(c));
    }
    assert(val.size()==8);
    for(int k=1;k<8;k++){
        Ga a{},b{};
        for(int i=0;i<8;i++){
            Ga r=val[i][k].red(32);
            a=a+r*(i==4?9:1);
            b=b+r*r*(i==4?-7:1);
        }
        if(!a.zero(16)||!b.zero(32))return false;
    }
    return true;
}
long long candidates=0;
void check(const Regular&w,const Shell&phase){
    map<Row,Part> orbits;
    for(auto r:phase.rows)for(auto c:r->rows)for(int s:{-1,1}){
        set<Row> orbit;
        for(int h:{0,1,4,5}){
            Row x{};
            for(int i=0;i<8;i+=2){
                auto t=c[dd[i][h]]*((h&1)?-s:s);
                x[i]=t.a;x[i+1]=t.b;
            }
            orbit.insert(x);
        }
        Part a;
        for(auto x:orbit)a.add(x);
        if(below(a.cost,phase.cost))orbits[*orbit.begin()]=a;
    }
    Row goal{};
    for(int i=0;i<8;i+=2)goal[i+1]=2*(w.a[0][i].b+w.a[0][i^4].b);
    vector<Part> L;
    for(auto&[k,a]:orbits)L.push_back(a);
    auto go=[&](auto&&self,int i,const Part&t)->void{
        if(t.rows.size()==4){
            if(t.even&&t.sum==goal){++candidates;assert(!passes(w,t.rows));}
            return;
        }
        for(int k=i;k<int(L.size());k++)
          if(t.rows.size()+L[k].rows.size()<=4&&below(L[k].cost,minus5(phase.cost,t.cost))){
            Part h=t;
            for(auto&x:L[k].rows)h.add(x);
            self(self,k,h);
          }
    };
    go(go,0,Part{});
}
template<class Action>void run(Action action){
    prepare();
    map<int,bool> flags;
    int n=0,t=0;
    direction1791::run([&](int j,const Basis&H,const Z&z,int mask,
                transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p){
        bool miss=false;
        if(z[N+2]==0&&z[N+3]==-P&&z[N+4]==0){
            ++t;
            if(!flags.count(j)){
                flags[j]=misses(H,v);
            }
            miss=flags.at(j);
            assert(miss==(j!=14&&j!=18&&j!=19));
            check(e.w,p[0]);
            n+=miss;
        }
        action(j,H,z,mask,e,v,p,miss);
    });
    assert(t==786&&n==746&&flags.size()==33&&candidates==45774);
    cout<<"Contact "<<n<<" "<<flags.size()<<" "<<candidates<<endl;
}
}
#ifndef OCT60_CONTACT_EXTRA
int main(){
    wide::init();
    energy1791::read();
    contact1791::run([](auto&&...){});
}
#endif
