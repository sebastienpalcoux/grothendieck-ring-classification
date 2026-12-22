// The mixed interpretation at (3,7).  Assertions enabled, C++17.
// Input as octmultipairdefects with supports and case flags.
// Output signed records, supports and case flags.
#define OCTMULTIPAIRDEFECTS_INCLUDE
#include "octmultipairdefects.cc"
namespace isolate120{
using namespace pairwhole120;
using saturate120::Grid;

struct Sections{
    Basis W;
    set<Tag> seen;
    Sections(const Basis&E):W(doubled(E)){
        Slice(kernel(W,254),0).each([&](F z){
            z=residue(z,16);
            if(!six120::C.good(z,0,false))return false;
            auto p=second120::profile(z,0,false);assert(p);
            assert(!leading2(p->first,p->second));
            return false;
        });
    }
    void group(Tag tag){
        if(!seen.insert(tag).second)return;
        auto [s,code,n,a,b]=tag;
        int m=code&255;
        assert(a==1);
        if(b){assert(b==1&&s==4&&m==152);return;}
        assert((s==2||s==4)&&(n==4||n==8));
        auto R=kernel(W,m);
        for(int j=0;j<n;j++)cut(R);
        F h=power(residue(half(power(rho,4,32)),16),n/4,16);
        Slice(R,n).each([&](F v){
            auto z=times2(h,residue(v,16),16);
            if(bit(z)!=(code>>8)||!invariant(z)||!six120::C.good(z,0,false))return false;
            for(int g=1;g<8;g++){
                F d=times2(act(g^4,z),z,8)-times2(act(g,z),act(4,z),8);
                if(residue(d,8)!=F{})return false;
            }
            auto p=second120::profile(z,0,false);assert(p);
            assert(!leading2(p->first,p->second));
            assert((radical(z)[6]*(1<<(n/4)))%16==0);
            return false;
        });
    }
};
void linear(System A){
    A.vanish(18);A.vanish(19);
    for(int m:{12,14,60,204}){
        auto L=A;
        for(int i=0;i<7;i++)if(!(m>>label[i]&1))
            for(int j:{0,7,14})L.vanish(i+j);
        System::Row t{};
        t[4]=System::m/(m==12?32:16);
        assert(!L.T.add(t));
        t={};t[11]=System::m/64;
        assert(!L.T.add(t));
    }
}
void run(char**argv){
    pairsieve120::init();
    auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream f(argv[2],ios::binary),g(argv[3],ios::binary),k(argv[4],ios::binary);
    ofstream dst(argv[5],ios::binary),fo(argv[6],ios::binary),fk(argv[7],ios::binary);
    assert(f&&g&&k&&dst&&fo&&fk);
    Signed a;Clip c;Universal U;
    map<int,Global>I,J;
    map<int,Sections>B;
    map<int,pairpeak120::Mesh>M;
    map<F,Grid>T;map<F,set<Indices>> used;
    set<int>P,R;set<Basis>E;
    int n=0,tests=0,kept=0,checked=0;
    map<int,int>counts;
    while(a.read(f)){
        int b=g.get(),kind=k.get();auto&r=L.at(a.pos-1);++n;
        assert(b>0&&b<=64&&kind>=0);
        if(kind==4||kind==6){
            ++checked;
            assert(pairmask(r)==10&&!a.xy[4]&&!a.xy[10]&&abs(a.xy[11])==16);
            int e=c.tighten(r,a,other_label(10));F y{e,a.pos};
            auto&G=T.try_emplace(y,10,r,O.at(r.id),c.E[e]).first->second;
            auto K=matrix(r,a);
            if(used[y].insert(Indices(G,K,a)).second){
                ++tests;
                auto&Q=B.try_emplace(e,c.E[e]).first->second;
                auto&A=I.try_emplace(e,3,7,c.E[e],U).first->second;
                auto&Z=J.try_emplace(e,7,3,c.E[e],U).first->second;
                Joint P(G,K,a,A,Z);
                for(auto&plan:P.left){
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
            kind&=~4;
            if(!kind)continue;
            auto&H=M.try_emplace(e,c.E[e],U).first->second;
            pairpeak120::reduce(kind,b,H.odd7);
            if(!kind)continue;
        }
        ++counts[kind];++kept;
        a.write(dst);fo.put(char(b));fk.put(char(kind));
        P.insert(a.pos);R.insert(r.id);E.insert(r.E);
    }
    dst.close();fo.close();fk.close();
    assert(n==8314&&f.eof()&&g.get()==-1&&k.get()==-1&&dst&&fo&&fk);
    cout<<"Mixed "<<checked<<" systems "<<tests<<" lattices "<<B.size()<<endl;
    for(auto[k,n]:counts)cout<<"Case "<<k<<" "<<n<<endl;
    cout<<"Retained "<<kept<<" "<<P.size()<<" "<<R.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRISOLATE_INCLUDE
int main(int argc,char**argv){assert(argc==8);isolate120::run(argv);}
#endif
