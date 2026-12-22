// Joint tests with two active eighth-rotation modes and one at four.
// Compile under C++17 with assertions enabled.
#define OCTMULTIFIVEBLOCKS_INCLUDE
#include "octmultifiveblocks.cc"
namespace angle120 {
using namespace block120;
using block120::Class;
using block120::Profile;

// The order of the three columns is 8, 120, 12.
struct All {
    using Row=RowSpace::R;
    static constexpr int m=RowSpace::M;
    RowSpace& P;
    vector<int> first,active;
    Tri<21> H{m};
    Col order{};
    int calls=0;
    static constexpr int stop=2000000,limit=80000;
    int val=100;

    All(RowSpace& P):P(P){
        for(int i=2;i<6;i++)if(P.b[i])active.push_back(i);
        first=active;
        for(int i=0;i<2;i++)if(P.cap[i])first.push_back(i);
        for(int h=1;h<8;h++){
            int u=0;
            for(int i:active)u|=sign(label[i],h)>0?1:2;
            if(u==3)continue;
            for(auto& r:P.S.L)val=min(val,PS::sval(r[0]-r[h]));
        }
        int b=1<<max(0,8-val/4);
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

// Extra tests after dividing a negative-indicator row by two.
struct Extra {
   Tri<21> G{RowSpace::M};
   using R=RowSpace::R;
   RowSpace& X;
   Extra(RowSpace& X,const Basis& B):X(X){
     static auto Y=maps8();
     constexpr int M=RowSpace::M;
     for(auto z:B)for(int h=0;h<8;h++){
        F b=act(h,z);F A[5][2]{};
        for(int l=0;l<=4;l++){
            for(int k=0;k<2;k++){
                F u{};for(int i=0;i<8;i++)u=u+b[i]*Y[k][i];
                A[l][k]=residue(u,2048);
            }
            b=act(5,times2(b,b,2048));
        }
        for(int d=0;d<=3;d++)for(int k=0;k<2;k++){
            int f=M/(16*16*(1<<d));
            for(int l=0;l<(1<<max(0,d-1));l++){
                R r{};
                for(int t=0;t<=d;t++){
                    int m=1<<max(0,t-1);
                    int s=t==d||(t&&(l&m))?1:-1;
                    X.coeff(t,l%m,[&](int a,int i,int n){X.add(r,a,i,s*f*m*n*A[d-t][k][i]);});
                }G.add(r);
            }
        }
     }
     G.reduce();
   }
   bool pos(const PS::Col& x){
       for(auto& a:G.A){U r=0;for(int i=0;i<21;i++)r+=a[i]*U(x[i]);if(r&(G.m-1))return true;}return false;
   }
};
using block120::Gram;
using contact120::Survey;
using contact120::Gate;

// Complete the three columns using the full Gram matrices.
struct Joint {
    using Orbit=Multiset::Entry;
    using Arr=array<Z,Probe::ns>;
    struct Entry:Orbit{
        array<vector<Z>,7> data;
    };
    int calls=0,limit=14000000;
    RowSpace& X;
    All& A;
    vector<int> first;
    vector<Entry> pool;Entry base{};
    vector<int> ids;
    vector<int> v;
    array<int,7> masks{};

    Gate* G=nullptr;
    Joint(RowSpace& X,All& A):X(X),A(A),first(A.first),v(A.active){
        for(int i:first){
            int best=20;
            for(int j=1;j<256;j+=2){
                int n=__builtin_popcount(unsigned(j));
                if(n>=best)continue;
                bool ok=true;
                for(int k=0;k<(i<2?6:0);k++){
                    if((k==i||k<2&&!X.cap[k]))continue;
                    int a=0;for(int h=0;h<8;h++)if(j>>h&1)a+=sign(label[i]^label[k],h);
                    if(a)ok=false;
                }
                if(i>=2)for(int k:v)if(k!=i){
                    int a=0;for(int h=0;h<8;h++)if(j>>h&1)a+=sign(label[i]^label[k],h);
                    if(a)ok=false;
                }
                if(ok){masks[i]=j;best=n;}
            }
            assert(best<=8);
        }
        for(int h=0;h<8;h++)base.reps.push_back(h);
        for(auto& r:X.out){
            Entry e{};e.r=r;Multiset::orbit(e);
            X.X=r;e.v=PS::sval(X.eval(0)[0]);pool.push_back(move(e));
        }
        sort(pool.begin(),pool.end(),[&](auto& a,auto& b){
            for(int i:first)if(a.g[i][2]!=b.g[i][2])return a.g[i][2]>b.g[i][2];
            return a.r<b.r;
        });
        fill(base,true);
    }
    // Scale 256 for the fourth or eighth rotation at twist one.
    int n(int i,int g,const Entry& e,bool ind){
        int s=0;
        if(i<2){
            if(ind)s=32*(1+sign(4,g))+2*((X.a[0]-X.b[0])*sign(1,g)+(X.a[1]-X.b[1])*sign(5,g));
            else s=e.r[0]*sign(1,g)+e.r[1]*sign(5,g);
        }else{
            if(ind){
                s=256*(g==0);
                for(int k:v)s-=4*X.b[k]*sign(label[k],g);
            }else for(int k:v)s+=e.r[k]*sign(label[k],g);
        }
        return s;
    }
    // Contributions to integrality and the adjacent congruence.
    void fill(Entry& e,bool ind=false){
        if(e.ready)return;
        e.ready=true;
        Mat a[4]{};
        if(ind){
            for(int i=0;i<4;i++)for(int g=0;g<8;g++)a[i][g]=X.S.S.P[i].p[g].divide(12);
        }else{
            X.X=e.r;assert(X.check(0)&&X.check(1)&&X.check(2));
            for(int i=0;i<4;i++)a[i]=X.column[i];
            assert(X.vc==e.v);
        }
        for(int h:e.reps){
            Z inv=Probe::shrink(a[0][h],e.v).inv();
            Arr f{};
            int cursor=0;
            for(int d=0;d<4;d++){
                Z row[8]{};
                for(int k=0;k<8;k++){
                    row[k]=Probe::shrink(a[d][h^k],e.v)*inv;
                    if(!d)f[cursor++]=row[k];
                    else for(int j=0;j<=k;j++)f[cursor++]=row[k]*row[j].bar();
                }
            }
            assert(cursor==Probe::ns);
            for(int i:first)if(ind||e.r[i]){
                auto& d=e.data[i];
                int ac=3;
                d.resize(ac*Probe::ns);
                int w=0;
                for(int k=0;k<8;k++)if(masks[i]>>k&1)w+=sign(label[i],k)*n(i,h^k,e,ind);
                int c=w*n(i,h,e,ind);
                int r=ind&&i>=2?(h==0?256:0):(ind&&i<2&&(masks[i]>>h&1))?n(2,h,e,true)*sign(label[i],h):0;
                for(int k=0;k<Probe::ns;k++){
                    d[ac*k]=d[ac*k]+f[k]*U(c);
                    d[ac*k+1]=d[ac*k+1]+f[k]*f[k]*U(c);
                    d[ac*k+2]=d[ac*k+2]+f[k]*U(r);
                }
            }
        }
        if(ind)for(int i:first)for(int k=0;k<Probe::ns;k++){
            auto& d=e.data[i];
            d[3*k+1]=d[3*k+1]-d[3*k+2]*d[3*k+2];
        }
    }
    bool test(int i){
       for(int k:ids)if(pool[k].r[i])fill(pool[k]);
       auto& b=base.data[i];
       for(int t=0;t<int(b.size());t++){
          if(t%3==2)continue;
          Z z=b[t];
          for(int k:ids)if(pool[k].r[i])z=z+pool[k].data[i][t];
          if(!z.div(65536<<(t%3==1)))return false;
       }
       return true;
    }
    Probe* M=nullptr;
    bool complete(){
       M->ids=ids;
       M->sol=0;
       M->visit();
       return M->sol&&!G->removes(*M);
    }

    ll pattern[8]{};
    Extra* E=nullptr;
    void record(){
        // A row orbit of multiplicity one at valuation zero must
        // allow the sign character of binary label 5.
        for(int k:ids){
            auto& e=pool[k];
            if(e.v==0&&count(ids.begin(),ids.end(),k)==1&&!(Survey::mask(e.r)&32)){
                ++pattern[0];return;
            }
        }
        int u=0,w=0,b=0,h=0;
        for(int k:ids){
            auto& e=pool[k]; auto& x=e.r;
            int c=abs(x[0]),d=abs(x[2]),t=abs(x[5]),s=e.s;
            if(!c&&!d)continue;
            int l=count(ids.begin(),ids.end(),k),m=Survey::mask(x);
            assert(!x[16]);
            if(c){assert((c==32||c==64)&&(!u||u==c));u=c;}
            if(d){assert((d==32||d==64)&&(!w||w==d));w=d;}
            if(max(c,d)==64)assert(s==2&&l==1);
            else{
                assert(E->pos(x));
                if(l>1&&e.v)assert(e.v==4&&
                   ((s==2&&m==(c?18:20))||(s==4&&m==150)));
            }
            if(c&&d){
                assert(s>=4);
                b+=s;
                if(s*l==4)assert(s==4&&m==150&&e.v==4);
            }
            if(l==1||s*l<8||!e.v)continue;
            assert(t==0||t==32);
            if(s==2)assert(!t&&!(c&&d));
            if(c){
                for(int i=8;i<20;i++)assert(x[i]==0);
                assert(abs(x[20])==4);
                h|=1;
            }
            if(d){
                if(!t)assert(abs(x[20])==4);
                h|=2;
            }
        }
        assert(!b||(b==8&&u==32&&w==32));
        ++pattern[h ? 3+h : 1+b/4];
    }
    void search(int d,int start,const Gram& left){
        if(++calls>=limit)return;
        if(d==int(first.size())){record();return;}
        int i=first[d];
        if(!left[i][2]){
            if(!test(i))return;
            if(i==v.back()&&!complete())return;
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
            for(int l=0;l<7;l++)if(!subtract(v[l],x.g[l])){ok=false;break;}
            if(!ok)continue;
            ids.push_back(k);search(d,k,v);ids.pop_back();
            if(calls>=limit)return;
        }
    }
};

using oddpair120::Lists;

void unit_tests(Lists& L,const Lattice& A,const vector<Class>& opts){
    for(auto& x:Lists::base(A,opts)){
        auto r=radical(power(x.z,95,16));
        assert(!(r[4]%8)&&!(r[7]%8));
        auto t=radical(x.z);
        assert(rem2(t[7],8)==0);
    }

    for(int m:{18,20,60,84,150}){
        for(auto& x:L.labels(A,1,m)){
            auto t=radical(x.z),r=radical(power(x.z,95,16));
            assert(x.sg>1&&x.sg<256&&(m&x.sg));
            if(x.sg==2&&m==18)assert(!(t[2]%16)&&rem2(t[1],8)==4);
            if(x.sg==4){
                assert(rem2(r[1],8)==4);
                if(m!=60)assert(rem2(r[4],8)==4);
                if(m==84)assert(!(r[0]%16));
            }
        }
    }
}

void lattice_test(Stable& H,const Basis& B,int y){
    // On induction, span of all translates of the order.
    Tri<64> G(64);
    for(auto& a:B)for(auto& b:basis)for(int h=0;h<8;h++){
        RowU<64> r{};
        for(int g=0;g<8;g++){
            F z=times2(b,act(g^h,a),64);
            for(int j=0;j<8;j++)r[8*g+j]=z[j];
        }
        G.add(r);
    }
    for(int e=0;e<2;e++){
        RowU<64> r{};
        for(int g=0;g<8;g++){
            F c=Space::cv(H.P[0].p[g].divide(12)),ic=power(c,383,64);
            assert(times2(ic,c,64)==one);
            int b=sign(4,g);
            F x=(2+16*(g==0||g==2))*one,z=(2*b)*one;
            if(e)x=(6+4*b)*one+(y*(2*sign(1,g)+4*sign(5,g)))*Space::cv(root[2]);
            F d=residue(times2(x,ic,64)+z,64);
            for(int j=0;j<8;j++)r[8*g+j]=d[j];
        }
        assert(!G.add(r));
    }
}

constexpr Profile supported={256,128,128,256,0,128,128,256,0,256,0,128,128,0,256,0,-96};

struct Work {
    Lists lists;
    contact120::Survey survey;
    contact120::ExtraBounds tags;
    ll total=0,count=0,rows=0,retained=0,pattern[8]{},hard=0;
    int maxrows=0,maxwalk=0;
    set<Profile> pending;
    set<Basis> orders;

    bool exclude(const Basis& B,const Spec& a,Vac& V,
                 const vector<Class>& opts,pair120::Work& P){
        ++total;
        auto p=profile(a);
        if(p!=supported||!a[off+Y12]||!a[off+X12+4]||!a[off+X12+3])return false;
        ++count;
        Stable H(a,0,V);Space S(4,H);assert(S.lambda()&&S.gamma());
        Restrict R(H,B);assert(!R.fail&&P.signs.bits(R.A)==32);
        RowSpace X(a,S,B);All A(X);A.rec();
        assert(abs(X.x[1])==8&&abs(X.x[3])==16&&abs(X.x[4])==16);
        assert(!X.x[0]&&!X.x[2]&&!X.x[5]&&abs(X.y[0])==8);
        for(int i=1;i<6;i++)assert(!X.y[i]);
        assert(A.calls<A.stop&&int(X.out.size())<A.limit);
        assert((A.first==vector<int>{2,5,0})&&A.val==12);
        maxrows=max(maxrows,A.calls);
        rows+=X.out.size();
        Joint J(X,A);
        assert(J.masks[0]==5&&J.masks[2]==3&&J.masks[5]==3);
        assert(!tags.tests[p][0]&&tags.tests[p][3]>=601790&&tags.tests[p][6]>=762410);
        PS Old(a,4,0,S,B);
        Probe M(Old,2,5,P.angles.covers(a,32));
        M.pool.resize(J.pool.size());J.M=&M;
        for(int k=0;k<int(J.pool.size());k++){
            auto& r=J.pool[k].r;
            if(r[2]||r[5]){
                auto& x=M.pool[k];
                x.r=r;M.init(x);
            }
        }
        Gate U(survey,P.angles,R.A,a,opts,2,5,false);
        Extra E(X,B);J.E=&E;J.G=&U;
        J.search(0,0,X.goal);
        assert(J.calls<J.limit);
        maxwalk=max(maxwalk,J.calls);
        for(int i=0;i<8;i++)pattern[i]+=J.pattern[i];
        unit_tests(lists,R.A,opts);
        assert(contact120::Primitive(S,B,2,5).den<=2);

        if(J.pattern[4]+J.pattern[6]){
            assert(abs(X.y[0])==8);
            lattice_test(H,B,X.y[0]/8);
            ++hard;
        }
        return true;
    }
    bool keep(const Basis& B,Odd&,const Spec& a,Vac& V,
              const vector<Class>& opts,pair120::Work& P){
        if(exclude(B,a,V,opts,P))return false;
        ++retained;orders.insert(B);pending.insert(profile(a));return true;
    }
    void report()const {
        cout<<"Angular profiles "<<total<<" tested "<<count<<" rows "<<rows<<endl;
        cout<<"Multisets";
        for(int i=0;i<8;i++)if(pattern[i])cout<<" "<<i<<":"<<pattern[i];
        cout<<" hard "<<hard<<" work "<<maxrows<<" "<<maxwalk<<endl;
        cout<<"Angular survivors "<<retained<<" profiles "<<pending.size()<<" orders "<<orders.size()<<endl;
    }
};
}
#ifndef OCTMULTIFIVEANGULAR_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    plus120::Work W;pair120::Work P;contact120::Work T;
    oddpair120::Work U;phase120::Work Z;block120::Work M;angle120::Work A;
    for(auto& B:c.O){
        auto z=c.search(B);if(z.empty())continue;
        Odd L(4,0,B);
        for(auto& a:z){
            auto opts=F.pass(L,a);if(opts.empty())continue;
            F.orders.insert(B);
            if(!W.exclude(B,L,a,F.V)&&P.keep(B,a,F.V,opts)&&
               T.keep(B,L,a,F.V,opts,P)&&U.keep(B,L,a,F.V,opts,P)&&
               Z.keep(B,L,a,F.V,opts,P)&&M.keep(B,L,a,F.V,opts,P))
                A.keep(B,L,a,F.V,opts,P);
        }
    }
    c.report();F.report();fiveunits::Trace().check(F.single);
    W.report();P.report();T.report();U.report();Z.report();M.report();A.report();
}
#endif
