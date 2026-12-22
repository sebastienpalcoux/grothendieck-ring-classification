// Final exclusion of (3,7) among the three further pairs. C++17 with
// assertions. Catalog, records, support masks and case masks as in
// octmultipairisolate. Output records and support masks.
#define OCTMULTIPAIRISOLATE_INCLUDE
#include "octmultipairisolate.cc"
namespace pairfive120{
using namespace full120;
using saturate120::Grid;
using pairwhole120::Tag;

// Integral valuation and fifteenth power at five, up to scalar.
bool contact(F z,bool ind){
    z=residue(z,16);
    auto p=second120::profile(z,0,ind);assert(p);
    int m=p->first;
    if(m&2)return false;
    auto&t=six120::C.masks[m];
    F iz=normal(mul(z,t.inv,16),16);
    auto&u=six120::C.H.at(pack4(iz));assert(u.size()==1);
    F h=normalodd(prod(u.front().second,t.b),5);
    F b=mododd(radical(h),5);
    for(int i=0;i<8;i++)if((b[i]!=0)!=(i==6))return false;
    return true;
}

// Use the leading-term bit of the mixed-powers test for contact at
// five, a stronger requirement. Load a whole list before matching.
struct Codes{
    Engine B;
    explicit Codes(const pairwhole120::Global&G):B(3,7,G){}
    void insert(Tag t){
        if(B.pool.count(t))return;
        B.load(t);
        for(auto&u:B.pool.at(t)){
            bool k=contact(u.x[0],!t[0]);
            if(!t[0])assert(k);
            else u.lead=k;
        }
    }
    bool test(const Xset&p,const Xset&q,F x){
        insert({});
        for(auto D:{&p,&q})for(auto&v:*D)insert(v.first);
        return B.possible(p,q,B.list({{},x}));
    }
};

// For the extension of the mixed test, only the x divisibility
// remains to be checked.
void linear(System A){
    A.vanish(18);A.vanish(19);
    for(int m:{12,14,60,204}){
        auto L=A;
        for(int i=0;i<7;i++)if(!(m>>label[i]&1))
            for(int j:{0,7,14})L.vanish(i+j);
        System::Row t{};t[4]=System::m/(m==12?32:16);
        assert(!L.T.add(t));
    }
}
void run(char**argv){
    pairsieve120::init();auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream f(argv[2],ios::binary),g(argv[3],ios::binary),k(argv[4],ios::binary);
    ofstream dst(argv[5],ios::binary),fo(argv[6],ios::binary);
    assert(f&&g&&k&&dst&&fo);
    Signed a;Clip c;pairwhole120::Universal U;
    map<int,pairwhole120::Global>I,J;map<F,Grid>T;map<int,Codes>C;
    map<int,isolate120::Sections>D;
    map<F,map<pairwhole120::Indices,PlanMix>> used;
    set<int>P,R;set<Basis>E;map<int,int>counts;
    int n=0,kept=0,systems=0,mixed=0,total=0,tries=0;
    while(a.read(f)){
        int b=g.get(),kind=k.get();auto&r=L.at(a.pos-1);++n;
        int h=pairmask(r);
        assert(b>0&&b<=64);
        if(h!=10){
            assert(!kind);
            a.write(dst);fo.put(char(b));
            P.insert(a.pos);R.insert(r.id);E.insert(r.E);
            ++kept;++counts[h];continue;
        }
        assert(kind==2||kind==7);
        ++total;
        int e=c.tighten(r,a,other_label(10));F y{e,a.pos,kind};
        auto&G=T.try_emplace(y,10,r,O.at(r.id),c.E[e]).first->second;
        auto K=matrix(r,a);
        auto&A=I.try_emplace(e,3,7,c.E[e],U).first->second;
        auto&B=J.try_emplace(e,7,3,c.E[e],U).first->second;
        auto key=pairwhole120::Indices(G,K,a);
        auto it=used[y].find(key);
        if(it==used[y].end()){
            ++systems;
            pairwhole120::Joint Z(G,K,a,A,B);
            if(kind==7){
                ++mixed;
                assert(!a.xy[4]&&!a.xy[10]&&abs(a.xy[11])==16);
                auto&Q=D.try_emplace(e,c.E[e]).first->second;
                for(auto&plan:Z.left){
                    if(bitshape(plan)==1)continue;
                    int disjoint=0;
                    for(Tag t:plan){
                        Q.group(t);
                        if(!t[4])disjoint++;
                    }
                    assert(disjoint);
                }
                linear(G.system(K));
            }
            it=used[y].try_emplace(key,Z.I,a.xy[G.k],Z.left,K).first;
        }
        auto&Q=C.try_emplace(e,A).first->second;
        for(auto&[p,q]:it->second.opts)if(b&shape(p,q)){
            ++tries;
            assert(!Q.test(p,q,column(r,a)));
        }
    }
    dst.close();fo.close();
    assert(n==4858&&f.eof()&&g.get()==-1&&k.get()==-1&&dst&&fo);
    cout<<"Mixed "<<mixed<<" "<<D.size()<<endl;
    cout<<"Five "<<total<<" "<<systems<<" "<<C.size()<<" "<<tries<<endl;
    for(auto[h,m]:counts)cout<<"Pair "<<h<<" "<<m<<endl;
    cout<<"Retained "<<kept<<" "<<P.size()<<" "<<R.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRFIVE_INCLUDE
int main(int argc,char**argv){assert(argc==7);pairfive120::run(argv);}
#endif
