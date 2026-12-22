// Four equal masses at primitive sixteenth roots. C++17 with assertions.
#define OCTMULTIFIVETRIPLE_INCLUDE
#include "octmultifivetriple.cc"
namespace seven120 {
using namespace norm120;
using norm120::Class;
using norm120::Profile;
constexpr Profile target=
    {256,128,128,256,0,192,64,192,64,192,64,192,64,0,256,0,-96};
constexpr int modes[]={2,6,3,7}; // Last four entries of radical().

// The last coordinate records the possibility of a leading sqrt(6)
// coefficient at five. For the code at three use the same orientation
// and scalar conventions as in octmultifivecontact.cc.
struct Candidate {
    F z;
    int sg,code,lead;
    bool operator<(const Candidate& y) const {
        return tie(z,sg,code,lead)<tie(y.z,y.sg,y.code,y.lead);
    }
};
struct Candidates {
    using Vec=vector<Candidate>;
    using Key=tuple<Basis,int,int>;
    map<Key,Vec> cache;
    map<int,set<int>> heads;
    static int code5(F w){
        auto r=radical(w);int u=0;
        for(int j:{0,2,4,6})u=5*u+((r[j]%5+5)%5);
        return u;
    }
    const set<int>& lead5(int mask){
        if(heads.count(mask))return heads.at(mask);
        auto& out=heads[mask];
        F r=basis[2]-2*one,s=basis[3]-3*x;
        for(int a=0;a<5;a++)if(!a||(mask&2))
            for(int b=0;b<5;b++)if(!b||(mask&4))for(int c=1;c<5;c++){
                F w=a*r+b*s+c*prod(r,s),t=one;
                for(int i=0;i<15;i++)t=six120::mododd(prod(t,w),5);
                out.insert(code5(t));
            }
        return out;
    }
    const Vec& list(const Lattice& A,int n,int mask){
        Key k{A.a,n,mask};auto it=cache.find(k);
        if(it!=cache.end())return it->second;
        using namespace six120;
        assert(0<=n&&n<=2);
        Lattice H(64);
        for(auto& y:Restrict::dual(A))H.add((4<<n)*y);
        Slice S(kernel(H.a,mask),0);
        set<Candidate> out;
        auto& leads=lead5(mask);
        S.each([&](F z){
            for(int m:C.coarse[pack3(z)]){
                auto& t=C.masks[m];
                if(!t.sig||t.sig==255)continue;
                int u=contact120::sign_mask(t.sig);
                if(u!=1&&!(u&mask))continue;
                auto jt=C.H.find(pack4(normal(mul(residue(z,16),t.inv,16),16)));
                if(jt==C.H.end())continue;
                F v=normal(residue(z,16),16);
                for(auto& [a,b]:jt->second){
                    F w=mododd(prod(a,t.a),3);
                    if(!(m&1)&&tr(w)%3)continue;
                    int lead=!(m&2)&&leads.count(code5(mododd(prod(b,t.b),5)));
                    out.insert({v,u,contact120::code3(w,m),lead});
                }
            }
            return false;
        });
        if(!n)for(auto& y:out)assert((y.code&1)&&!y.lead);
        return cache.emplace(k,Vec(out.begin(),out.end())).first->second;
    }
};

// A nonzero sqrt(2) component modulo the radical of three.
static bool lead3(int code){
    if(code&1)return false;
    F w{};code/=2;
    for(int i=7;i>=0;i--){w[i]=code%3;code/=3;}
    assert(!code);
    return radical(w)[4]%3!=0;
}
using Row=PS::Col;
using Sig=array<F,8>;
using Data=array<int,7>; // four J residues, signature and the two tests
using Key=tuple<int,int,Row>; // mask, valuation, row of x coordinates
using Parts=array<Key,3>;
struct Moments {
    using Table=map<Sig,set<Data>>;
    const Lattice& A;
    Candidates& L;
    RowSpace& X;
    map<Key,Table> tabs;
    Table goals;
    set<Parts> seen;
    ll counts[3]{};
    static Data datum(F z,int n,int sg,int code,int lead){
        F a=radical(z);Data r{0,0,0,0,sg,lead3(code),lead};
        for(int j=0;j<4;j++)r[j]=rem2((1<<n)*a[4+j],16);
        return r;
    }
    static Sig collect(F z,const array<F,2>& d,bool ind=false){
        Sig t{};int j=0;
        for(int h:{0,1,2,4}){
            for(int g:{0,2}){
                F f=times2(act(g^h,z),d[g/2],32);
                int u=ind?(-1-8*(g==0)):1,v=ind?(8*(g==0)-1):1;
                t[j]=t[j]+(2*u)*f;
                t[j+1]=t[j+1]+v*norm120::square(f);
            }
            t[j]=residue(t[j],32);t[j+1]=residue(t[j+1],32);j+=2;
        }
        return t;
    }
    Moments(const Lattice& A,Candidates& L,RowSpace& X,const List& opts):A(A),L(L),X(X){
        array<F,2> d{};
        for(int g:{0,2})d[g/2]=residue(Space::cv(X.S.S.P[0].p[g].divide(12).inv()),32);
        for(auto u:opts){
            assert(u.code==162&&u.at5);
            goals[collect(u.z,d,true)].insert(datum(u.z,0,0,u.code,u.at5));
        }
        assert(!goals.empty());
    }
    const Table& tab(const Key& k){
        if(tabs.count(k))return tabs.at(k);
        auto& out=tabs[k];auto& [mask,n,r]=k;
        X.X=r;auto c=X.eval(0);array<F,2> d{};
        for(int g:{0,2})d[g/2]=residue(Space::cv(c[g].divide(n).inv()),32);
        for(auto& y:L.list(A,n,mask)){
            auto b=collect(y.z,d);
            for(int u=1;u<16;u+=2){
                Sig a{};
                for(int j=0;j<8;j++)a[j]=residue((j%2?u*u:u)*b[j],32);
                out[a].insert(datum(u*y.z,n,y.sg,y.code,y.lead));
            }
        }
        return out;
    }
    static Sig sub(Sig x,const Sig& y){
        for(int j=0;j<8;j++)x[j]=residue(x[j]-y[j],32);
        return x;
    }
    void paired(const Parts& k){
        auto& R=tab(k[0]);auto& S=tab(k[1]);auto& T=tab(k[2]);
        int m=get<0>(k[0]);
        for(auto& [a,I]:R){
            auto it=T.find(a);if(it==T.end())continue;
            for(auto& [b,B]:goals){
                auto jt=S.find(sub(sub(b,a),a));if(jt==S.end())continue;
                for(auto& x:I)if(x[5])for(auto& y:it->second){
                    if(!((m&8)?x:y)[6])continue;
                    for(auto& z:jt->second)for(auto& t:B){
                        bool ok=true;
                        for(int j=0;j<4;j++){
                            auto& u=(m>>modes[j]&1)?x:y;
                            if(rem2(t[j]-u[j]-z[j],16))ok=false;
                        }
                        assert(!ok);
                    }
                }
            }
        }
    }
    void regular(const Parts& k){
        auto& R=tab(k[0]);auto& S=tab(k[1]);auto& T=tab(k[2]);
        for(auto& [a,I]:R)for(auto& [b,B]:goals){
            Sig rem=sub(b,a);
            for(auto& [c,J]:S){
                auto it=T.find(sub(rem,c));if(it==T.end())continue;
                for(auto& y:J)for(auto& z:it->second){
                    if(!(y[5]||z[5])||!(y[6]||z[6]))continue;
                    for(auto& x:I)for(auto& t:B){
                        bool ok=true;
                        for(int j=0;j<4;j++)if(rem2(t[j]-x[j]-y[j]-z[j],16))ok=false;
                        if(!ok)continue;
                        assert(x[4]==32&&y[4]!=1&&z[4]!=1);
                        for(int h:modes)assert(y[4]!=(1<<h)||y[4]!=z[4]);
                    }
                }
            }
        }
    }
    void check(Parts k){
        int m=get<0>(k[0]);
        if(m!=254){
            assert(get<0>(k[1])==254&&!get<1>(k[1]));
            int j=get<0>(k[2]);
            assert((m==60&&j==240)||(m==84&&j==152)||(m==150&&j==90));
            ++counts[0];if(seen.insert(k).second)paired(k);
        }else{
            sort(k.begin(),k.end());
            assert(get<0>(k[0])==254&&!get<1>(k[0]));
            if(!get<1>(k[2])){
                ++counts[1];L.list(A,0,254);return;
            }
            assert(get<1>(k[1])==1&&get<1>(k[2])==1);
            ++counts[2];if(seen.insert(k).second)regular(k);
        }
    }
};

struct Search:angle120::Joint {
    using angle120::Joint::Joint;
    ll tally[4]{},pass[4]{};
    void finish(Moments& M){
        assert(ids.size()==3);
        Parts k{};
        for(int j=0;j<3;j++){
            auto& e=pool[ids[j]];
            int mask=Survey::mask(e.r);
            assert(e.v>=0&&e.v%4==0&&e.v<=8);
            assert(e.s==(mask==254?8:4));
            for(int t=0;t<4;t++)assert(e.r[t+2]==((mask>>modes[t]&1)?128/e.s:0));
            auto r=e.r;for(int i=0;i<14;i++)r[i]=0;
            k[j]={mask,e.v/4,r};
        }
        M.check(k);
    }
    void visit(int d,int start,const block120::Gram& remain,Moments& M){
        assert(++calls<limit);
        if(d==4){finish(M);return;}
        int i=first[d];
        if(!remain[i][2]){
            ++tally[d];
            if(!test(i))return;
            ++pass[d];visit(d+1,start,remain,M);return;
        }
        while(start<int(pool.size())){
            bool ok=true;
            for(int j=0;j<d;j++)if(pool[start].r[first[j]])ok=false;
            if(ok)break;
            ++start;
        }
        for(int k=start;k<int(pool.size());k++){
            auto& x=pool[k];if(!x.r[i])return;
            if(x.g[i][2]>remain[i][2])continue;
            auto r=remain;bool ok=true;
            for(int l=0;l<7;l++)if(!subtract(r[l],x.g[l])){ok=false;break;}
            if(!ok)continue;
            ids.push_back(k);visit(d,k,r,M);ids.pop_back();
        }
    }
};
struct Work {
    Candidates all;
    ll total=0,seen=0,rows=0,retained=0;
    ll tally[4]{},pass[4]{},patterns[3]{};
    int maxrows=0,maxwalk=0;
    set<Profile> pending;
    set<Basis> orders;
    bool exclude(const Basis& B,const Spec& a,Vac& V,const vector<Class>& opts){
        ++total;if(profile(a)!=target)return false;
        ++seen;
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        Restrict R(H,B);assert(!R.fail);
        RowSpace X(a,S,B);All A(X);A.rec();
        assert(A.calls<A.stop&&int(X.out.size())<A.limit);
        assert((A.active==vector<int>{2,3,4,5}));
        maxrows=max(maxrows,A.calls);rows+=X.out.size();
        Search J(X,A);for(int i:J.v)assert(J.masks[i]==51);
        Moments M(R.A,all,X,Lists::base(R.A,opts));
        J.visit(0,0,X.goal,M);maxwalk=max(maxwalk,J.calls);
        for(int i=0;i<4;i++){tally[i]+=J.tally[i];pass[i]+=J.pass[i];}
        for(int i=0;i<3;i++)patterns[i]+=M.counts[i];
        return true;
    }
    bool keep(const Basis& B,Odd&,const Spec& a,Vac& V,
              const vector<Class>& opts,pair120::Work&){
        if(exclude(B,a,V,opts))return false;
        ++retained;orders.insert(B);pending.insert(profile(a));return true;
    }
    void report() const {
        cout<<"Four modes "<<total<<" tested "<<seen<<" rows "<<rows<<endl;
        for(int i=0;i<4;i++)cout<<"Four stage "<<i+1<<" "<<tally[i]<<" "<<pass[i]<<endl;
        cout<<"Four shapes";for(ll t:patterns)cout<<" "<<t;
        cout<<" work "<<maxrows<<" "<<maxwalk<<endl;
        cout<<"Four survivors "<<retained<<" profiles "<<pending.size()<<" orders "<<orders.size()<<endl;
    }
};
}
#ifndef OCTMULTIFIVESEVEN_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    oddpair120::Work U;phase120::Work Z;block120::Work M;angle120::Work A;norm120::Work N;triple120::Work D;seven120::Work G;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts)&&
               T.keep(B,L,a,F.V,opts,P)&&U.keep(B,L,a,F.V,opts,P)&&
               Z.keep(B,L,a,F.V,opts,P)&&M.keep(B,L,a,F.V,opts,P)&&A.keep(B,L,a,F.V,opts,P)&&
               N.keep(B,L,a,F.V,opts,P)&&D.keep(B,L,a,F.V,opts,P))
                G.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();Z.report();M.report();A.report();N.report();D.report();G.report();
}
#endif
