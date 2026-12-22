// Two groups on U2 for the full pair at valuation seven.
// Signed lifts and masks of octmultipairfive on input.
// The associated Python checker handles the angular cuts.
#define OCTMULTIPAIRFIVE_INCLUDE
#include "octmultipairfive.cc"
namespace twoshift120{
using namespace full120;
using saturate120::Grid;
using pairwhole120::Tag;
using pairwhole120::Global;
using pairwhole120::Universal;
using pairwhole120::Indices;

// Test the entries on the projective sections, rather than just
// one representative of a residual cost.
struct CheckShift{
    Engine B;
    struct Term{
        map<full120::Mix,set<pair<int,int>>> T;
    };
    map<Obj,Term> back;
    set<F> tested;
    explicit CheckShift(const Global&G):B(2,3,G){}
    void insert(const Obj&u){
        auto[it,fresh]=back.try_emplace(u);
        if(!fresh)return;
        auto&W=it->second.T;
        auto[t,x]=u;
        assert(t[0]==4&&(t[1]&255)==60&&t[2]==4&&t[3]==1&&t[4]==0);
        full120::Terms T(2,3,t,x,false);
        for(auto&z:B.load(t)){
            auto f=residue(z.x[0],16);
            auto p=second120::profile(f,0,false);assert(p);
            int code=p->first;
            if((code==104||code==105)&&tested.insert(f).second){
                 assert(pairwhole120::signature(code)==(code==104?5:4));
                 assert(residue(times2(act(5,f),f,8)-
                                times2(act(1,f),act(4,f),8),8)!=F{});
                 if(code==105)assert((code&1)&&!pairfive120::contact(f,false));
            }
            auto q=T.eval(z);
            for(int a=1;a<=15;a+=2)W[q.scale(a)].emplace(code,z.lead);
        }
    }
    void test(const Obj&p,const Obj&q,F x){
        auto&a=B.list(p);auto&b=B.list(q);auto&g=B.list({{},x});
        insert(p);insert(q);
        for(auto&[v,h]:a)for(auto&[w,m]:g){
            auto j=b.find(w.sub(v));
            if(j==b.end()||!(Engine::join(h,j->second)&(40u|(40u<<6))))continue;
            for(auto[z,d]:back[p].T.at(v))for(auto[t,e]:back[q].T.at(j->first)){
                if(!d&&!e)continue;
                assert(min(z,t)==104&&max(z,t)<=105);
                assert(abs(p.second[2])==16&&abs(q.second[2])==16);
            }
        }
    }
};

void mesh(const Basis&W,const Universal&U){
    assert(!pairpeak120::Mesh::odd(2,3,W,U));
    F u=basis[3]-3*::x,t=prod(u,basis[2]-2*::one);
    int a=32,b=32;
    for(auto z:W){
        a=gcd(a,pairing(u,z));b=gcd(b,pairing(t,z));
    }
    assert(a==8&&b==8);
}
void run(char**argv){
    pairsieve120::init();auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream f(argv[2],ios::binary),g(argv[3],ios::binary);
    assert(f&&g);
    Signed a;Clip c;Universal U;
    map<int,Global>I,J;map<F,Grid>T;map<int,CheckShift>C;
    map<F,map<Indices,PlanMix>> used;
    int n=0,s=0,systems=0,total=0;
    while(a.read(f)){
        int b=g.get();auto&r=L.at(a.pos-1);++n;
        assert(0<b&&b<=64);
        if(b==64)continue;
        assert(pairmask(r)==3&&(b&7)==int((b&1)|2)&&!a.xy[4]);
        assert(a.xy[8]==-16&&(!a.xy[10]||abs(a.xy[10])==16));
        ++total;
        int e=c.tighten(r,a,other_label(3));F y{e,a.pos};
        auto&G=T.try_emplace(y,3,r,O.at(r.id),c.E[e]).first->second;
        auto K=matrix(r,a);
        auto&A=I.try_emplace(e,2,3,c.E[e],U).first->second;
        auto&B=J.try_emplace(e,3,2,c.E[e],U).first->second;
        auto key=Indices(G,K,a);auto it=used[y].find(key);
        if(it==used[y].end()){
            ++systems;
            pairwhole120::Joint P(G,K,a,A,B);
            it=used[y].try_emplace(key,P.I,a.xy[G.k],P.left,K).first;
        }
        auto[j,fresh]=C.try_emplace(e,A);
        if(fresh)mesh(c.E[e],U);
        auto&Q=j->second;
        auto x=column(r,a);
        for(auto&[p,q]:it->second.opts){
            if(shape(p,q)!=2)continue;
            assert(p.size()==1&&q.size()==1);
            if(!Q.B.possible(p,q,Q.B.list({{},x})))continue;
            ++s;Q.test(p[0],q[0],x);
        }
    }
    assert(f.eof()&&g.get()==-1&&n==2586);
    int sections=0;
    for(auto&[e,Q]:C)sections+=int(Q.tested.size());
    cout<<"Shift "<<total<<" "<<systems<<" "<<C.size()<<" "<<s<<" "<<sections<<endl;
}
}
#ifndef OCTMULTIPAIRTWOSHIFT_INCLUDE
int main(int argc,char**argv){assert(argc==4);twoshift120::run(argv);}
#endif
