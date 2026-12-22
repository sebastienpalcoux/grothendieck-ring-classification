// A primitive label, orbit parity and the residues at three for q=32, j=0.
// Use in the verification directory. Optional arguments are the input
// octmultisparse records at j=0 and the output record file.
#define OCTMULTISPARSE_INCLUDE
#include "octmultisparse.cc"

namespace edge120{
using namespace low120;
using namespace uppermom;

bool leading2(int m,const F&a){
   return !(m&1)&&(radical(a)[4]%3);
}
bool induction_ok(const F&z,int l){
    auto b=profile(z,0,true);assert(b);
    if(!leading2(b->first,b->second))return false;
    int k=2^l;
    auto inv=power(residue(z,16),95,16);
    for(int h=1;h<8;h++){
        auto d=times2(inv,act(h,z),16);
        F a=8*d;
        for(int g=0;g<8;g++)if(sign(g,k)>0)a=a-act(g,d);
        if(residue(a-4*sign(4,h)*::one,16)!=F{})return false;
    }
    return true;
}
bool odd_ok(const F& z){
    auto b=profile(z,0,false);assert(b);
    if(leading2(b->first,b->second))return false;
    int s=six120::C.masks[b->first].sig;
    for(int k:{1,4,5}){
       int q=0;
       for(int g=0;g<8;g++)if(sign(k,g)<0)q|=1<<g;
       if(s==q||s==255-q)return true;
    }
    return false;
}
struct Tests{
    bool odd=true;
    int mask=0;
    explicit Tests(const Basis&E){
        auto W=doubled(E);
        mask=(1<<3)|(1<<6)|(1<<7);
        induction(W).each([&](F z){
            if(six120::C.good(z,0,true)){
               for(int k:{3,6,7})if((mask>>k&1)&&!induction_ok(residue(z,16),k))mask^=1<<k;
            }
            return !mask;
        });
        if(!mask)return;
        Slice s(kernel(W,254),0);
        if(s.each([&](F z){return six120::C.good(z,0,false)&&!odd_ok(residue(z,16));})){odd=false;mask=0;}
    }
};
}

namespace edge120 {
// A linear test for a single off-induction row. At columns 0..6 use x,
// 7..13 use z, 14..20 use u. The conductor order is 12,60,8,40,24,120,5.
struct System{
    static constexpr int N=21,m=8192;
    using Row=RowU<N>;
    Tri<N> T{m};
    void vanish(int i){
        Row r{};r[i]=1;T.add(r);
    }
    void known(const array<int,17>&p){
        int b[]={p[12],p[13],p[3],p[5],p[4],p[6]};
        for(int i=0;i<6;i++)if(!b[i]){vanish(i+7);vanish(i+14);}
        vanish(20);
        if(p[9]==D)vanish(13);
        int t=(D+p[9])/2;
        if(ll(D)*(t+p[8])==2LL*p[8]*p[8])vanish(6);
        // The two Gram equalities below require b_8 = 1/2.
        if(p[3]==D/2&&abs(p[10])==D/2){
            Row r{};r[16]=1;r[2]=U(-4*signum(p[10]));T.add(r);
        }
        if(p[3]==D/2&&abs(p[11])==D/2){
            Row r{};r[16]=1;r[9]=U(2*signum(p[11]));T.add(r);
        }
    }
    void parity(const Basis&A,const Basis&E){
        // Nonzero coefficient vectors of the rotations. The others vanish.
        Row K[4][4][7]{};
        for(int i=0;i<7;i++){
            K[0][0][i][i]=K[1][0][i][7+i]=1;
            if(i<2)K[2][1][i][14+i]=1;
            else if(i<6){
                K[3][1][i][14+i]=1;
                K[3][3][i][14+i]=i<4?U(-1):1;
            }
        }
        for(int d=0;d<=3;d++)for(int l=0;l<4;l++)for(auto b:D0){
            Row u{};
            for(int i=0;i<7;i++)for(int k=0;k<N;k++)
                u[k]+=K[d][l][i][k]*U(b[i])*(m/8);
            T.add(u);
        }
        static auto R=lens::highmaps();
        for(auto b:E)for(auto&L:R){
            Row u{};
            for(int i=0;i<8;i++)for(int k=0;k<7;k++)
                u[k]+=U(b[i])*U(L[i][k])*(m/256);
            T.add(u);
        }
        for(auto a:A)for(int h=0;h<8;h++){
            F b=residue(act(h,a),m),X[6][2]{};
            for(int j=0;j<=5;j++){
                for(int r=0;r<2;r++){
                    F v{};for(int i=0;i<8;i++)v=v+b[i]*R[r][i];
                    X[j][r]=residue(v,m);
                }
                b=residue(act(5,times2(b,b,m)),m);
            }
            for(int d=0;d<=5;d++)for(int l=0;l<(1<<max(0,d-1));l++)for(int r=0;r<2;r++){
                Row u{};
                for(int j=0;j<=min(d,3);j++){
                    int q=1<<max(j-1,0);
                    int s=(j<d&&(j==0||!(l&q)))?-1:1;
                    for(int i=0;i<7;i++)for(int k=0;k<N;k++)
                        u[k]+=K[j][l%q][i][k]*U(X[d-j][r][i])*q*U(s)*(32>>d);
                }
                T.add(u);
            }
        }
        T.reduce();
    }
    bool divisible(int v)const{
        Row u{};u[16]=m/v;
        auto L=T;
        return !L.add(u);
    }
    // Returns 2 if U_2 is even on all nonunit positions. Returns 1
    // for evenness restricted to signed row orbits of size at most four.
    int test(){
        if(!divisible(64))return 0;
        for(int l=0;l<2;l++){
            Row u{};
            for(int i=0;i<7;i++)for(int b=0;b<4;b++)
                u[i]+=U(D0[4*l+b][i])*(m/16);
            T.add(u);
        }
        if(divisible(128))return 2;
        for(int g=1;g<8;g++){
            auto L=T;
            for(int i=0;i<7;i++)if(sign(g,2^label[i])<0)
                for(int j=0;j<3;j++)vanish(i+7*j);
            if(!divisible(128))return 0;
            T=L;
        }
        return 1;
    }
};

struct Energy{
    Bounds32 light;
    vector<pair<Line,ll>> more;
    Energy():light(light120::bounds()){
        ifstream f("octmultiedge.txt");assert(f);
        ll x,y,t,h,a;
        while(f>>x>>y>>t>>h){
            assert(max({abs(x),abs(y),abs(t)})<=150000000);
            assert(0<=h&&h<=5000000&&t>=0);
            Coeff A{},B{};
            for(int i=0;i<7;i++){
                assert(f>>a&&abs(a)<=50000);
                A[i]=-a*a;B[i]=20000*a-100*h*sign(2,i+1);
            }
            more.emplace_back(Line(Cut(x*100,(y-h)*100,t*100,0,A,B),true),100*h);
        }
        assert(f.eof()&&more.size()==29);
    }
    bool proves(const array<int,17>&p,int k)const{
        Spec a{};auto o=low120::slots();a[o[0]]=D;
        for(int i=1;i<18;i++)a[o[i]]=p[i-1];
        int b=1023;
        for(auto&u:light.V)b&=u.mask(u.val(a,2));
        ll rhs=k==7?1474:2500;
        for(auto&[u,h]:more)b&=u.mask(u.val(a,2)-denom*((rhs*h+9999)/10000));
        return !b;
    }
};

int other(const array<int,17>&p){
    if(p[0]||p[1]||p[2]||p[7]||p[3]!=D/2)return 0;
    int k=0;
    for(int j=1;j<4;j++)if(p[j+3]){
        if(k||p[j+3]!=D/2)return 0;
        k=(j==1?3:j==2?6:7);
    }
    return k;
}
using Counts=array<ll,4>;
struct Reduction{
    map<Basis,Tests> odd;
    map<array<int,17>,bool> real;
    map<pair<int,Basis>,System> parity;
    Counts cnt[4]{};
    const vector<Basis>&orders;
    Energy cost;
    explicit Reduction(const vector<Basis>&orders):orders(orders){}
    bool works(const LowRecord&r){
        int k=other(r.p);
        if(!k)return false;
        int j=k==3?0:k==6?1:2;
        cnt[0][j]+=r.ny;
        const auto& t=odd.try_emplace(r.E,r.E).first->second;
        if(!(t.mask>>k&1))return false;
        cnt[1][j]+=r.ny;
        auto[it,fresh]=parity.try_emplace(make_pair(r.id,r.E));
        if(fresh)it->second.parity(orders.at(r.id),r.E);
        auto u=it->second;u.known(r.p);
        int d=u.test();
        if(!d)return false;
        cnt[2][j]+=r.ny;
        if(d==1){
            if(r.p[11]!=-D/2)return false;
            auto[q,add]=real.try_emplace(r.p);
            if(add)q->second=cost.proves(r.p,k);
            if(!q->second)return false;
        }
        cnt[3][j]+=r.ny;
        return true;
    }
};
vector<LowRecord> filter(const vector<LowRecord>&records){
    auto O=basefour::orders(5,0);
    Reduction R(O);
    vector<LowRecord> out;set<Basis> lattices;set<int> orders;ll total=0;
    for(auto&r:records)if(!R.works(r)){
        out.push_back(r);lattices.insert(r.E);orders.insert(r.id);total+=r.ny;
    }
    for(auto a:R.cnt)cout<<"Edge "<<a[0]<<" "<<a[1]<<" "<<a[2]<<"\n";
    cout<<"After edge "<<lattices.size()<<" "<<orders.size()<<" "<<out.size()<<" "<<total<<endl;
    return out;
}
}
#ifndef OCTMULTIEDGE_INCLUDE
int main(int argc,char**argv){
    using low120::LowRecord;
    using edge120::filter;
    if(argc==1){
        low120::init();
        second120::normalizer=prod(global120::generators[4],global120::generators[4]);
        filter(sparse120::filter(0,light120::filter(light120::make_rows(0))));
    }else{
        assert(argc==3);
        prepare();six120::C.init();next120::cuts("octmultinext.txt");
        second120::normalizer=prod(global120::generators[4],global120::generators[4]);
        vector<LowRecord> rows;LowRecord r;
        ifstream f(argv[1]);assert(f);
        while(r.read(f))rows.push_back(r);
        assert(f.eof()&&rows.size()==58045);
        auto out=filter(rows);ofstream g(argv[2]);assert(g);
        for(auto&r:out)r.write(g);
        assert(g);
    }
}
#endif
