// A leading radical at three on the remaining half mass at eight.
// C++17 with assertions. Arguments: catalog, input, angular data, output.
#define OCTMULTISEVENCONTACT_INCLUDE
#include "octmultisevencontact.cc"
namespace sevenlead120 {
using namespace sevencontact120;

// Replace the contact condition by the valuation of J_2 at three.
struct Leading : Signature {
    static bool leading(int code){
        F v{}; int t=code/2;
        for(int j=7;j>=0;j--){v[j]=t%3;t/=3;}
        assert(!t);
        return edge120::leading2(code%2,v);
    }
    explicit Leading(const Basis&E):Signature(E){
        for(int k:z3)assert(leading(k));
        z3.clear();
        for(int k=0;k<6561;k++)if(leading(2*k))z3.insert(2*k);
    }
};

using Profile=array<int,17>;
struct Check {
    Restrict R;
    map<pair<int,Basis>,Low> systems;
    map<int,Leading> tags;
    map<int,Uniform> spaces;
    set<Profile> cert,used;
    int n=0,kept=0,six=0,primitive=0;
    ll reached=0,direct=0;
    bool test(int e,const Basis&E,Traits&t,Low u){
        t.tighten(u);
        for(int i=2;i<6;i++)assert(exact(u,1<<i)>=5);
        for(int i=0;i<8;i++)assert(PS::sval(t.C[i]-t.C[0]*U(sign(4,i)))>=6);
        XList B(t,2);B.generate(u);
        auto&Y=B.rows;
        auto&C=tags.try_emplace(e,E).first->second;
        vector<array<int,2>> m;
        int k=0;
        for(auto&d:Y){
            if(!frob(d,t))continue;
            auto h=C.test(d,t);
            if(!h[0])continue;
            assert(d.n%4==0&&d.s*d.t[2]*d.t[2]>=2);
            assert(__builtin_popcount(unsigned(d.mask))>=2);
            m.push_back(h);Y[k++]=d;
        }
        Y.resize(k);
        Select T(t,B,m);
        auto&space=spaces.try_emplace(e,E).first->second;
        optional<Linear<32>> X;
        bool hit=false;
        T.search([&](const Path&a){
            ++reached;
            if(!X)X.emplace(space,t,B);
            if(!X->ok(a))return false;
            assert(a.size()==1);
            int i=a.front();
            assert(Y[i].s==8&&Y[i].t[2]==2);
            if(t.b[4]==8&&t.b[3]==0&&t.b[5]==24){
                assert(m[i][1]==68&&Y[i].n==4);
            }else{
                assert(t.b[4]==0&&t.b[3]==8&&t.b[5]==8&&Y[i].n==8);
            }
            hit=true;
            return false;
        });
        assert(T.complete);
        return hit;
    }
    void exclude(const vector<Basis>&O,const LowRecord&r,const Signed&a){
        auto b=mass(r);assert(b[2]==16&&bmin(b)==3);
        F pattern{b[2],b[4],b[3],b[5]};
        sort(pattern.begin(),pattern.begin()+4);
        assert(pattern==F({0,8,8,16})||pattern==F({0,8,16,24}));
        bool hit=false;
        for(int w:{3,4}){
            Traits t(r,a,w);
            int e=R.get(r,a,t.h,w);
            if(e<0)continue;
            Basis E=R.E[e];
            auto[it,fresh]=systems.try_emplace(make_pair(r.id,E));
            if(fresh)it->second.parity(O.at(r.id),E);
            auto u=it->second;u.known(r.p);impose(u,b,a);
            int d=exact(u,60);
            if(w==3&&d<5)assert(R.get(r,a,t.h,4)<0);
            if(test(e,E,t,u))hit=true;
            if(d>=6)break;
        }
        if(hit){
            if(b[4]){
                assert(cert.count(r.p));
                used.insert(r.p);
                ++six;
            }else{
                Profile z{0,0,0,16,0,8,8,0,-14,32,0,0,8,8};
                for(int&x:z)x*=2048;
                assert(z==r.p);
                ++primitive;
            }
        }else ++direct;
    }
    void run(const char*catalogue,const char*source,const char*data,const char*dest){
        low120::init();
        second120::normalizer=prod(global120::generators[4],global120::generators[4]);
        auto L=catalog(catalogue);auto O=basefour::orders(5,0);
        ifstream d(data);assert(d);string line;
        while(getline(d,line)){
            Profile z{};istringstream s(line);for(int&x:z){assert(s>>x);x*=2048;}
            cert.insert(z);
        }
        ifstream f(source,ios::binary);ofstream o(dest,ios::binary);assert(f&&o);
        Signed a;
        while(a.read(f)){
            ++n;
            auto&r=L.at(a.pos-1);auto&p=r.p;
            if(p[0]||p[1]||p[2]||p[3]!=32768){a.write(o);++kept;continue;}
            exclude(O,r,a);
        }
        o.close();assert(o&&f.eof()&&n==18750&&kept==14390);
        assert(used==cert&&cert.size()==3);
        cout<<"Lifts "<<n<<" "<<kept<<endl;
        cout<<"Matched "<<reached<<" excluded "<<direct<<" "<<six<<" "<<primitive<<endl;
    }
};
}
#ifndef OCTMULTISEVENLEAD_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    sevenlead120::Check check;
    check.run(argv[1],argv[2],argv[3],argv[4]);
    return 0;
}
#endif
