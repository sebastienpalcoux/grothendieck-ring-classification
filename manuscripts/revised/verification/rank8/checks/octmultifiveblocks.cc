// Exceptional rotation profiles at q=16, j=0. C++17 with assertions enabled.
#define OCTMULTIFIVEPHASE_INCLUDE
#include "octmultifivephase.cc"

namespace block120 {
using namespace pair120;
using pair120::Class;
using pair120::Profile;
using pair120::Probe;

constexpr Profile mixed=
    {256,192,64,192,0,128,128,192,64,256,0,256,0,-128,256,0,-128};
constexpr Profile five=
    {208,256,0,192,64,128,128,256,0,128,128,256,0,-128,192,0,-96};

struct RowSpace {
    using Col=PS::Col;
    using R=RowU<21>;
    static constexpr int M=1<<18,q=16;
    using Block=array<int,6>;
    using Gram=array<Block,7>;
    Space& S;
    Tri<21> G{M};
    int eps=0;
    array<int,7> a{},b{},x{},y{};
    Gram goal{};
    Col cap{},X{};
    vector<Col> out;
    int vc=0;
    bool strict[4]{};
    Mat column[4]{};
    static int sval(Z z){return PS::sval(z);}
    static int idx(int t,int l){return (2-t)*7+l;}
    static void add(R& r,int t,int i,U c){r[idx(t,i)]+=c;}

    void masses(const Spec& v){
        auto p=[&](int k){assert(!(v[off+k]%(D/q)));return v[off+k]/(D/q);};
        assert(!p(C5)&&!p(M5));
        for(int i=0;i<6;i++){
            a[i]=p(A12+2*i);b[i]=p(A12+2*i+1);
            x[i]=p(X12+i);y[i]=p(Y12+i);
            if(i>=2)assert(!p(C12+i));
            else if(i==1&&p(C12+i)){
                assert(a[i]==12&&!b[i]&&p(C12+i)==4&&!y[i]);
                assert(abs(p(N12+i))==8);
                eps=signum(p(N12+i));
            }else assert(!p(C12+i)&&!p(N12+i));
            int m=i==1&&eps?2:1;
            int l=m==2?q-a[i]:b[i];
            assert(a[i]+l==q);
            if(a[i]&&abs(x[i])==a[i]){
                R w{};add(w,2,i,1);add(w,0,i,-4*signum(x[i])/m);G.add(w);
            }
            if(b[i]&&abs(y[i])==b[i]){
                R w{};add(w,2,i,1);add(w,1,i,2*signum(y[i]));G.add(w);
            }
            goal[i]={8*(q*a[i]-x[i]*x[i]),32*(q*b[i]-y[i]*y[i]),
                     128*a[i]*l/(m*m),-16*x[i]*y[i],32*l*x[i]/m,-64*a[i]*y[i]/m};
        }
        int t=p(T),r=p(X5),v5=p(Y5),n=p(N5),u=2*t-v5;
        assert(2*u-n==q);
        goal[6]={4*q*(t+r)-8*r*r,8*(q*u-v5*v5),8*(q*q-n*n),
                 8*r*(q-v5),8*r*(q-n),8*v5*(q-n)};
        for(int i=0;i<7;i++)for(int t=0;t<3;t++){
            int k=idx(t,i);cap[k]=goal[i][t];assert(cap[k]>=0);
            if(!cap[k]){R v{};v[k]=1;G.add(v);}
        }
    }
    // q times the coefficient K_l of the normalized odd frequencies.
    // The off-induction column at parameter sixteen is zero.
    template<class Add>
    void coeff(int t,int l,Add put) const {
        if(t<2){for(int i=0;i<7;i++)put(t,i,1);}
        if(t==2){
            if(l){put(2,0,1);put(2,1,1);}
            else{put(2,6,1);put(2,1,-eps);}
        }
        if(t==3){
            if(l==2&&eps)put(2,1,2);
            if(l%2)for(int i=2;i<6;i++)put(2,i,l==1||i>=4?1:-1);
        }
    }
    RowSpace(const Spec& v,Space& S,const Basis& B):S(S){
        masses(v);
        for(int t=1;t<4;t++)strict[t]=sval(S.S.P[t].p[0].divide(12))>0;
        for(int t=0;t<=3;t++)for(int l=0;l<(1<<max(0,t-1));l++)for(auto d:D0){
            R r{};
            coeff(t,l,[&](int a,int i,int b){add(r,a,i,b*d[i]*(M/8));});
            G.add(r);
        }
        for(auto& r:S.R){
            R t[4]{};
            for(int k=0;k<7;k++){
                Z h{};
                for(int l=0;l<8;l++){
                    Z z{};
                    for(int i=0;i<4;i++)z=z+root[i]*D0[(l&4)+i][k];
                    z=z.shift(l);
                    h=h+z*2*S.S.q0[l]*S.at(r,l);
                }
                int g=M/(512*q);
                add(t[0],0,k,h.a*g);add(t[1],0,k,h.b*g);
                add(t[2],0,k,h.c*g);add(t[3],0,k,h.d*g);
            }
            for(auto w:t)G.add(w);
        }
        static auto Y=maps8();
        for(auto z:B)for(int h=0;h<8;h++){
            F b=act(h,z);
            F A[5][2]{};
            for(int l=0;l<=4;l++){
                for(int k=0;k<2;k++){
                    F u{};for(int i=0;i<8;i++)u=u+b[i]*Y[k][i];
                    A[l][k]=residue(u,2048);
                }
                b=act(5,times2(b,b,2048));
            }
            for(int d=0;d<=4;d++)for(int k=0;k<2;k++){
                int f=M/(8*q*(1<<d));
                for(int l=0;l<(1<<max(0,d-1));l++){
                    R r{};
                    for(int t=0;t<=d;t++){
                        int m=1<<max(0,t-1);
                        int s=t==d||(t&&(l&m))?1:-1;
                        coeff(t,l%m,[&](int a,int i,int n){add(r,a,i,s*f*m*n*A[d-t][k][i]);});
                    }
                    G.add(r);
                }
            }
        }
        G.reduce();
    }
    Mat eval(int t,int l=0) const {
        Mat a{};
        for(int g=0;g<8;g++){
            Z z{};
            for(int k=0;k<4;k++){
                int u=0;
                coeff(t,l,[&](int d,int i,int b){u+=b*X[idx(d,i)]*D0[k+(g&4)][i];});
                assert(!(u%8));z=z+root[k]*U(u/8);
            }
            a[g]=z.shift(g);
        }
        return a;
    }
    bool check(int t){
        if(!t){
            auto& c=column[0];c=eval(0);vc=sval(c[0]);
            if(vc>=24||vc!=sval(c[4]))return false;
            Mat y{};for(int i=0;i<8;i++)y[i]=c[i]*S.S.q0[i];
            return S.test(y)&&!S.S.apply(y,true);
        }
        for(int m=t;m<=(t==1?1:3);m++){
            auto& a=column[m];a={};
            for(int l=0;l<(1<<(m-1));l++){
                auto y=eval(m,l);
                for(int g=0;g<8;g++)a[g]=a[g]+y[g]*root[l<<(3-m)];
            }
            for(auto u:a)if(sval(u)<vc+strict[m])return false;
        }
        return true;
    }
};

using Col=RowSpace::Col;
using Gram=RowSpace::Gram;
using Block=RowSpace::Block;

// The three by three Gram matrix of the entries in one mode.
Block cost(const Col& r,int s,int i){
    int x=r[14+i],z=r[7+i],u=r[i];
    return {s*x*x,s*z*z,s*u*u,s*x*z,s*x*u,s*z*u};
}
bool subtract(Block& g,const Block& r){
    for(int k=0;k<6;k++)g[k]-=r[k];
    auto [a,b,c,x,y,z]=g;
    if(a<0||b<0||c<0||a*b<x*x||a*c<y*y||b*c<z*z)return false;
    return 1ll*a*b*c+2ll*x*y*z>=1ll*a*z*z+1ll*b*y*y+1ll*c*x*x;
}

// Primitive masses are on scale 16.
// The off-induction coefficients are on scale 32 except at sixty.
struct Search {
    using Row=RowSpace::R;
    static constexpr int m=RowSpace::M;
    RowSpace& P;
    vector<int> first,active;
    Tri<21> H{m};
    Col order{};
    int calls=0;
    static constexpr int stop=5000000,limit=50000;
    int val=100;

    Search(RowSpace& P):P(P){
        active=P.eps?vector<int>{2,3,1}:vector<int>{2,4};
        first=active;
        if(!P.eps)first.push_back(6);
        for(int h=1;h<8;h++){
            int u=0;
            for(int i:active)u|=sign(label[i],h)>0?1:2;
            if(u==3)continue;
            for(auto& r:P.S.L)val=min(val,PS::sval(r[0]-r[h]));
        }
        int b=1<<max(0,8-val/4);assert(b%4==0);
        int l=20;
        for(int i:first)order[l--]=i;
        for(int k=20;k>=0;k--)if(find(first.begin(),first.end(),k)==first.end())order[l--]=k;
        assert(l==-1);
        for(auto& r:P.G.A){
            Row x{};for(int k=0;k<21;k++)x[k]=r[order[k]];H.add(x);
        }
        for(int g=0;g<8;g++){
            Row x{};int j=20;for(int i:active)x[j--]=sign(label[i],g)*(m/b)*(i==1?2:1);
            H.add(x);
        }
        H.reduce();
    }
    void rec(int h=20,int mask=0){
        if(++calls>stop||int(P.out.size())>=limit)return;
        if(h==20-int(first.size())&&!mask)return;
        if(h==13-int(first.size())&&!P.check(0))return;
        if(h==6-int(first.size())&&!P.check(1))return;
        if(h==-1){
            int s=PS::size(mask);
            auto g=P.goal;
            for(int i=0;i<7;i++)if(!subtract(g[i],cost(P.X,s,i)))return;
            if(P.check(2))P.out.push_back(P.X);
            return;
        }
        int k=order[h];auto& r=H.A[h];U u=0;
        for(int l=h+1;l<21;l++)u-=r[l]*P.X[order[l]];
        if(u&(r[h]-1))return;
        int step=m/r[h],z=(u&(m-1))/r[h];
        if(!z){P.X[k]=0;rec(h-1,mask);}
        int bm=mask|(1<<(k%7)),s=PS::size(bm);
        bool fresh=PS::size(mask)<s;
        if(fresh)for(int l=h+1;l<21;l++){
            int t=order[l];if(s*P.X[t]*P.X[t]>P.cap[t])return;
        }
        int hi=isqrt(P.cap[k]/s),lo=!mask||fresh?1:-hi;
        for(int x=lo+rem2(z-lo,step);x<=hi&&calls<stop;x+=step)if(x){
            P.X[k]=x;rec(h-1,bm);
        }
    }
};

struct Multiset {
    using Vec=array<Z,11>;
    int width=6;
    struct Entry {
        Col r{};
        Gram g{};
        int v=0,s=0;
        vector<int> reps;
        Vec sig[7]{};
        bool ready=false;
    };
    RowSpace& P;
    const vector<int>& active;
    const vector<int>& first;
    vector<Entry> pool;
    Entry base{};
    vector<int> ids;
    int calls=0,solutions=0;
    static constexpr int stop=200000000;
    ll counts[7]{},passes[7]{},projected=0;
    array<int,7> shift{};

    // Entries from induction at 64V and on P at 256Q.
    int nv(const Entry& e,int g,bool ind) const {
        int v=0;
        if(ind){
            v=64*(g==0);
            for(int i:active)v-=(i==1?4:P.b[i])*sign(label[i],g);
        }else{
            for(int i:active)v+=e.r[i]*(i==1?2:1)*sign(label[i],g);
            assert(v%4==0);
            v/=4;
        }
        return v;
    }
    int nq(const Entry& e,int g,bool ind) const {
        assert(!P.eps);
        int s=sign(1,g),t=sign(5,g),u=sign(4,g);
        if(ind)return 32+32*s+16*t+24*u;
        return e.r[0]*s+e.r[1]*t+2*e.r[6]*u;
    }
    static void orbit(Entry& e){
        int mask=0;for(int i=0;i<21;i++)if(e.r[i])mask|=1<<(i%7);
        for(int g=0;g<8;g++){
            bool ok=true;
            for(int h:e.reps){
                int t=0;
                for(int i=0;i<7;i++)if(mask>>i&1)t|=sign(label[i],g^h)>0?1:2;
                if(t!=3)ok=false;
            }
            if(ok)e.reps.push_back(g);
        }
        e.s=e.reps.size();assert(e.s==PS::size(mask));
        for(int i=0;i<7;i++)e.g[i]=cost(e.r,e.s,i);
    }
    void fill(Entry& e,bool ind=false){
        if(e.ready)return;
        e.ready=true;
        Mat a[3]{};
        if(ind){
            for(int i=0;i<3;i++)for(int g=0;g<8;g++)
                a[i][g]=P.S.S.P[i].p[g].divide(12);
        }else{
            P.X=e.r;assert(P.check(0)&&P.check(1)&&P.check(2));
            for(int i=0;i<3;i++)a[i]=P.column[i];
            e.v=P.vc;
        }
        for(int h:e.reps){
            Vec f{};
            Z inv=Probe::shrink(a[0][h],e.v).inv();
            for(int g=0;g<8;g++)f[g]=Probe::shrink(a[0][h^g],e.v)*inv;
            for(int i=1;i<=2;i++){
                Z w=Probe::shrink(a[i][h],e.v)*inv;
                f[7+i]=w*w.bar();
            }
            int n=nv(e,h,ind);
            for(int i:active){
                int k=shift[i];
                int w=n+sign(label[i],k)*nv(e,h^k,ind);
                assert(ind||!w||e.r[i]);
                if(w)for(int j=0;j<10;j++)e.sig[i][j]=e.sig[i][j]+f[j]*U(n*w);
            }
            if(P.eps)continue;
            int q=nq(e,h,ind);
            int w=0;for(int g=0;g<4;g++)w+=nq(e,g^h,ind);
            assert(ind||!w||e.r[6]);
            int t=0;
            for(int k:{1,2,4}){
                e.sig[6][t]=e.sig[6][t]+f[k]*U(q*w);
                e.sig[6][t+1]=e.sig[6][t+1]+f[k]*f[k]*U(q*w);
                if(ind&&h<4)e.sig[6][8+t/2]=e.sig[6][8+t/2]+f[k]*U(n);
                t+=2;
            }
            if(width>6){
                Z z=Probe::shrink(a[1][h],e.v)*inv;
                Z v=Probe::shrink(a[1][h^1],e.v)*inv;
                e.sig[6][6]=e.sig[6][6]+z*z.bar()*U(q*w);
                e.sig[6][7]=e.sig[6][7]+v*z.bar()*U(q*w);
            }
        }
        if(ind&&!P.eps)for(int i=0;i<3;i++){
            auto& s=e.sig[6];
            s[2*i+1]=s[2*i+1]-s[8+i]*s[8+i]*16;
        }
    }
    bool check(int i){
        Vec v=base.sig[i];
        int n=i==6?width:10;
        for(int h:ids)if(pool[h].r[i]){
            auto& e=pool[h];fill(e);
            for(int k=0;k<n;k++)v[k]=v[k]+e.sig[i][k];
        }
        for(int k=0;k<n;k++)if(!v[k].div(i==6?(65536<<(k<6?k%2:0)):4096))return false;
        return true;
    }
    Multiset(RowSpace& P,Search& A):P(P),active(A.active),first(A.first){
        if(!P.eps&&!P.x[1]&&!P.x[3]&&!P.x[4]&&!P.x[5]&&!P.y[1]&&P.y[4])width=8;
        for(int i:active){
            int k=1;
            for(;k<8;k++){
                bool ok=true;
                for(int j:active)if(i!=j&&sign(label[i]^label[j],k)>0)ok=false;
                if(ok)break;
            }
            assert(k<8);shift[i]=k;
        }
        for(int g=0;g<8;g++)base.reps.push_back(g);
        fill(base,true);
        for(auto& v:P.out){
            Entry e{};e.r=v;orbit(e);
            pool.push_back(move(e));
        }
        sort(pool.begin(),pool.end(),[&](auto& a,auto& b){
            for(int i:first)if(a.g[i][2]!=b.g[i][2])return a.g[i][2]>b.g[i][2];
            return a.r<b.r;
        });
    }

    ll collapsed=0;
    // For the final column it suffices to keep the Gram matrix at five
    // and the local tests on this column. Discard all other costs.
    void compress(){
        set<array<U,38>> seen;
        vector<Entry> v;
        for(auto& e:pool){
            if(e.r[2]||e.r[4]){v.push_back(move(e));continue;}
            assert(e.r[6]);
            fill(e);
            array<U,38> key{};int p=0;
            for(int a:e.g[6])key[p++]=U(a);
            for(int i=0;i<width;i++){
                auto z=e.sig[6][i];
                for(U a:{z.a,z.b,z.c,z.d})key[p++]=a&131071;
            }
            if(!seen.insert(key).second){++collapsed;continue;}
            for(int i=0;i<6;i++)e.g[i]={};
            v.push_back(move(e));
        }
        pool.swap(v);
    }

    oddpair120::Projection* Y=nullptr;
    bool excludes(){
        if(!Y||ids.size()>2)return false;
        auto& x=pool[ids.front()];
        auto& y=pool[ids.back()];
        if(x.v%4||y.v%4||x.v>8||y.v>8)return false;
        if(ids.size()==1){
            if(x.s!=2&&x.s!=8)return false;
            assert(abs(x.r[2])==(x.s==2?64:32));
            return !Y->possible({x.s,x.v/4,contact120::Survey::mask(x.r)});
        }
        if(x.s!=4||y.s!=4||abs(x.r[2])!=32||abs(y.r[2])!=32)return false;
        if(contact120::Gate::match(x.r,y.r)&&Y->possible({8,x.v/4,254}))return false;
        return !Y->possible({4,x.v/4,contact120::Survey::mask(x.r),y.v/4,contact120::Survey::mask(y.r)});
    }
    set<array<U,38>> previous;
    // At the start of the supplementary column the available pool
    // is independent of the earlier choices. Remember failed sums.
    bool repeat(const Block& w){
        array<U,38> key{};int p=0;
        for(int x:w)key[p++]=U(x);
        Vec v{};
        for(int k:ids)if(pool[k].r[6]){
            auto& e=pool[k];fill(e);
            for(int i=0;i<width;i++)v[i]=v[i]+e.sig[6][i];
        }
        for(int i=0;i<width;i++){
            auto t=v[i];for(U x:{t.a,t.b,t.c,t.d})key[p++]=x&131071;
        }
        return !previous.insert(key).second;
    }
    void search(int d,int start,const Gram& left){
        if(++calls>=stop)return;
        if(d==int(first.size())){++solutions;return;}
        int i=first[d];
        if(!left[i][2]){
            counts[i]++;
            if(!check(i))return;
            if(i==2&&excludes()){projected++;return;}
            passes[i]++;
            if(i==4&&repeat(left[6]))return;
            search(d+1,start,left);return;
        }
        while(start<int(pool.size())){
            bool ok=true;
            for(int j=0;j<d;j++)if(pool[start].r[first[j]])ok=false;
            if(ok)break;
            ++start;
        }
        for(int k=start;k<int(pool.size());k++){
            auto& x=pool[k];if(!x.r[i])return;
            if(x.g[i][2]>left[i][2])continue;
            auto v=left;bool ok=true;
            for(int l=6;l>=(i==6?6:0);l--)if(!subtract(v[l],x.g[l])){ok=false;break;}
            if(!ok)continue;
            ids.push_back(k);search(d,k,v);ids.pop_back();
            if(solutions||calls>=stop)return;
        }
    }
};

struct Work {
    oddpair120::Lists lists;
    ll total=0,grams=0,units=0,count[2]{},rows[2]{},solutions[2]{};
    ll projected=0,collapsed=0,completed[2][7]{},passes[2][7]{},retained=0;
    int maxrows=0,maxwalk=0;
    set<Profile> profiles;
    set<Basis> orders;

    bool exclude(const Basis& B,const Spec& a,Vac& V,
                 const vector<Class>& opts,pair120::Work& P){
        ++total;
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        Restrict R(H,B);
        if(R.fail){assert(R.fail==8);++grams;return true;}
        set<oddpair120::Unit> candidates;
        for(auto& [m,z]:opts)if(R.A.contains(z))oddpair120::Lists::add(candidates,z,m,0);
        if(candidates.empty()){++units;return true;}
        auto p=profile(a);
        if(p!=mixed&&p!=five)return false;
        int k=p==five;++count[k];
        RowSpace X(a,S,B);assert(bool(X.eps)!=bool(k));
        Search A(X);A.rec();
        assert(A.calls<A.stop&&int(X.out.size())<A.limit);
        maxrows=max(maxrows,A.calls);
        rows[k]+=X.out.size();
        auto U=oddpair120::List(candidates.begin(),candidates.end());
        oddpair120::Projection Y(lists,R.A,a,P.angles,U);
        Multiset Q(X,A);
        if(k){
            assert(P.angles.rows[p].empty());
            Q.Y=&Y;Q.compress();
        }
        Q.search(0,0,X.goal);
        assert(Q.calls<Q.stop);maxwalk=max(maxwalk,Q.calls);
        if(Q.solutions){++solutions[k];return false;}
        projected+=Q.projected;collapsed+=Q.collapsed;
        for(int i:A.first){completed[k][i]+=Q.counts[i];passes[k][i]+=Q.passes[i];}
        return true;
    }
    bool keep(const Basis& B,Odd&,const Spec& a,Vac& V,
              const vector<Class>& opts,pair120::Work& P){
        if(exclude(B,a,V,opts,P))return false;
        ++retained;orders.insert(B);profiles.insert(profile(a));return true;
    }
    void report()const {
        cout<<"Block tests "<<total<<" Gram "<<grams<<" units "<<units<<endl;
        for(int k=0;k<2;k++){
            cout<<"Profile "<<k+1<<" "<<count[k]<<" rows "<<rows[k]<<" retained "<<solutions[k]<<endl;
            for(int i=0;i<7;i++)if(completed[k][i])
                cout<<"Column "<<conductor[i]<<" "<<completed[k][i]<<" "<<passes[k][i]<<endl;
        }
        cout<<"Projection "<<projected<<" grouped "<<collapsed<<" work "<<maxrows<<" "<<maxwalk<<endl;
        cout<<"Block survivors "<<retained<<" profiles "<<profiles.size()<<" orders "<<orders.size()<<endl;
    }
};
}
#ifndef OCTMULTIFIVEBLOCKS_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    oddpair120::Work U;phase120::Work Z;block120::Work M;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts)&&
               T.keep(B,L,a,F.V,opts,P)&&U.keep(B,L,a,F.V,opts,P)&&
               Z.keep(B,L,a,F.V,opts,P))
                M.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();Z.report();M.report();
}
#endif
