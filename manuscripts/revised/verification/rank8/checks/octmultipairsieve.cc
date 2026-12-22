// The three further pairs at valuation seven. C++17, assertions enabled.
// Arguments: projection file of octmultisplit, records and flags of
// octmultiproper, output records and one byte of alternatives per lift.
#define OCTMULTICLIP_INCLUDE
#include "octmulticlip.cc"

namespace pairsieve120 {
using namespace clip120;
using mirror120::Lists;
using mirror120::Profile;

void init(){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    uppermom::powers.init();uppermom::cosets.init();
}

// Count only lifts outside the split of octmulticlip.
vector<Signed> inputs(const vector<LowRecord>&L,const char*src,const char*flags){
    ifstream f(src,ios::binary),g(flags,ios::binary);
    Signed a;int n=0;
    vector<Signed> A;
    while(a.read(f)){
        int t=g.get();assert(0<=t&&t<=3);++n;
        if(!t&&pairmask(L.at(a.pos-1)))A.push_back(a);
    }
    assert(f.eof()&&g.get()==-1&&n==1596662&&A.size()==374862);
    return A;
}

// A second possible denominator, and the projective class of beta.
struct Test {
    int m=-1;
    Test(const Basis&E,int h){
        auto[i,j]=labels(h);int k=i^j;
        auto W=doubled(E);
        induction(W).each([&](F z){
            z=residue(z,16);
            if(!six120::C.good(z,0,true))return false;
            auto p=second120::profile(z,0,true);assert(p);
            if(m<0)m=p->first;
            assert(p->first==m);
            if(!m)assert(leading2(m,p->second));
            else assert(m==107&&h==3&&gcd(radical(z)[4],16)==4);
            F iz=power(z,95,16);
            bool fixed=true;
            for(int b=1;b<8;b++){
                F f=times2(iz,act(b,z),16),d=8*f;
                for(int g=0;g<8;g++)if(sign(g,k)>0){
                    F u=act(g,f);d=d-u;
                    if(residue(f-u,16)!=F{})fixed=false;
                }
                assert(residue(d-4*sign(4,b)*::one,16)==F{});
            }
            assert(!fixed);return false;
        });
        assert(m>=0);
        if(m==107){
            for(int a=2;a<32;a+=4)for(int b=1;b<32;b+=2){
                // a sqrt(2)+b sqrt(5), x^3-3x=sqrt(2).
                F t{-b,-3*a,0,a,2*b,0,0,0};
                bool ok=true;
                for(auto r:E)if(tr(prod(r,t))%32)ok=false;
                assert(!ok);
            }
        }
    }
};

// First bit: groups of size at most four.
// Bits 1+n/4: one group of eight and valuation n.
int local(const Lists&l,const Profile&p){
    int k=clip120::common(l,p);
    auto z=l.full.find(p.t);
    if(z!=l.full.end())for(auto&u:z->second){
        if(!p.ok(u.x)||!symmetric120::compatible(p,u.block.row))continue;
        assert(u.n%4==0&&0<=u.n&&u.n<=12);
        k|=2<<(u.n/4);
    }
    return k;
}
int other_label(int h){
    auto[i,j]=labels(h);
    return i^j^2;
}

void run(const char*prefix,const char*src,const char*flags,const char*dst,const char*bits){
    init();
    auto L=catalog(prefix);
    auto A=inputs(L,src,flags);
    map<pair<Basis,int>,Test> test;
    map<int,set<F>> seen;
    map<int,array<int,9>> counts;
    for(auto&a:A){
        auto&r=L.at(a.pos-1);int h=pairmask(r);
        auto&c=counts[h];++c[0];
        auto&t=test.try_emplace(make_pair(r.E,h),r.E,h).first->second;
        if(t.m)++c[1];
        seen[a.pos].insert(column(r,a));
    }
    cout<<"Classes "<<test.size()<<endl;
    auto O=basefour::orders(5,0);
    map<int,map<F,int>> rows;
    for(auto&[pos,X]:seen){
        auto&r=L.at(pos-1);
        Lists l(pairmask(r),r,O.at(r.id),X);
        map<Profile,int> d;
        for(auto&[p,_]:l.tests)d[p]=local(l,p);
        for(auto&x:X)rows[pos][x]=d.at(Profile(r,l.i,l.j,x));
    }
    ofstream f(dst,ios::binary),g(bits,ios::binary);
    assert(f&&g);
    Clip clip;
    set<int>P,I;set<Basis>E;
    int n=0;
    for(auto&a:A){
        auto&r=L.at(a.pos-1);int h=pairmask(r);
        auto&c=counts[h];
        int b=rows.at(a.pos).at(column(r,a));
        if(b&1)++c[2];
        if(b&30)++c[3];
        int i=clip.test(r,a,other_label(h));
        int t=clip.status[i];
        if(t==4)++c[4];
        else if(t==1||t==2)++c[5];
        else {assert(!t||t==3);b|=32;++c[6];}
        if(!b)continue;
        if(b&31)++c[7];
        ++c[8];++n;
        P.insert(a.pos);I.insert(r.id);E.insert(r.E);
        a.write(f);g.put(char(b));
    }
    f.close();g.close();assert(f&&g);
    for(auto&[h,c]:counts){
        cout<<"Pair "<<h;for(auto n:c)cout<<" "<<n;cout<<endl;
    }
    cout<<"Surviving "<<clip.E.size()<<" "<<P.size()<<" "<<I.size()
        <<" "<<E.size()<<" "<<n<<endl;
}
}
#ifndef OCTMULTIPAIRSIEVE_INCLUDE
int main(int argc,char**argv){
    assert(argc==6);
    pairsieve120::run(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
