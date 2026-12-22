// Two half masses with loss at conductor five. C++17 with assertions.
// Inputs: projection record, signed lifts of octmultithreefinish.
// Outputs: signed lifts, one byte of alternatives per surviving lift.
#define OCTMULTITHREEFINISH_INCLUDE
#include "octmultithreefinish.cc"

namespace losspair120 {
using namespace threegram120;
using mirror120::Profile;
using mirror120::Key;
using four120::PS;
int mode(const LowRecord&r){
    auto&p=r.p;
    if(!p[7]||p[0]||p[1]||p[2]||p[5])return 0;
    if(p[3]!=D/2)return 0;
    if(p[4]==D/2&&!p[6])return 3;
    if(p[6]==D/2&&!p[4])return 7;
    return 0;
}

// The test of octmultiedge with u_5=q(QW_4)_Y at index 20.
struct Low : edge120::System{

    void known(const array<int,17>&p){
        int b[]={p[12],p[13],p[3],p[5],p[4],p[6]};
        for(int i=0;i<6;i++)if(!b[i]){vanish(i+7);vanish(i+14);}
        if(!p[7])vanish(20);
        if(p[9]+p[7]==D){Row r{};r[20]=1;r[13]=U(-2);T.add(r);}
        if(p[9]==D)vanish(13);
        int t=(D-p[7]+p[9])/2;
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
            if(i==6)K[2][0][i][20]=1;else if(i<2)K[2][1][i][14+i]=1;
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
    void saturated(const LowRecord&r,const Signed&a,int l){
        known(r.p);
        int i=indexof(l),x=a.xy[i],y=a.xy[i+6];
        if(abs(x)==16){Row w{};w[i]=U(-4*signum(x));w[i+14]=1;T.add(w);}
        if(abs(y)==16){Row w{};w[i+7]=U(2*signum(y));w[i+14]=1;T.add(w);}
    }
    bool matching(int l)const{
        Row w{};w[16]=w[14+indexof(l)]=m/128;
        auto q=T;return !q.add(w);
    }
};

// The leading coefficient and the two-character obstructions.
// The return value for regular supports is a bit mask of signatures.
struct Projective {
    int number=-1,regular=0;
    Projective(const Basis&E,int l){
        auto W=doubled(E);set<F> target;
        induction(W).each([&](F z){
            z=residue(z,16);
            if(!six120::C.good(z,0,true))return false;
            auto t=second120::profile(z,0,true);assert(t);
            if(number<0)number=t->first;
            assert(number==t->first);
            auto u=radical(z);
            if(number==107)assert(gcd(u[4],16)==4);
            else assert(!number&&leading2(t->first,t->second));
            auto iz=power(z,95,16);
            bool fixed=true;
            int mask[2]={255,255};
            for(int i=1;i<8;i++){
                F f=times2(iz,act(i,z),16),v=8*f;
                for(int g=0;g<8;g++)if(sign(l^2,g)>0){
                    auto y=act(g,f);v=v-y;
                    if(residue(f-y,16)!=F{})fixed=false;
                }
                for(int j:{2,l})if(residue(v-4*sign(j,i)*::one,16)!=F{})
                    for(int k=0;k<8;k++)if(sign(k^j,i)>0)
                        mask[j==l]&=~(1<<k);
            }
            assert(!fixed);
            assert(mask[0]==mask[1]&&(mask[0]==16||(number&&mask[0]==32)));
            for(int d=1;d<16;d+=2)
                target.insert(F{rem2(d*u[4],16),rem2(d*u[l==3?6:7],16)});
            return false;
        });
        assert(number>=0);
        if(number)for(int a=2;a<32;a+=4)for(int b=1;b<32;b+=2){
            F w{-b,-3*a,0,a,2*b},y{2*b,-3*a,-b,a,-4*b,0,2*b};
            for(auto t:{w,y}){
                bool ok=true;
                for(auto r:E)if(tr(prod(r,t))%32)ok=false;
                assert(!ok);
            }
        }
        Slice(kernel(W,254),0).each([&](F z){
            if(!six120::C.good(z,0,false))return false;
            z=residue(z,16);auto u=radical(z);
            if(!target.count(F{u[4]&15,u[l==3?6:7]&15}))return false;
            auto t=second120::profile(z,0,false);assert(t);
            if(!number&&!leading2(t->first,t->second))return false;
            int sig=six120::C.masks[t->first].sig;
            if(sig&1)sig^=255;
            int ok=0;
            for(int h=1;h<8;h++){
                int q=0;for(int g=0;g<8;g++)if(sign(g,h)<0)q|=1<<g;
                if(q==sig)ok=1<<h;
            }
            assert(ok);regular|=ok;return false;
        });
        assert(!regular||number==107);
    }
};

struct Part{
    Key key{};F row{};
    Block block;
    F x{};
    int h,n;
};
struct Bank{
   int i,j,u,v;
   map<Profile,int> tests;
   set<pair<int,int>> keys;
   map<Key,vector<Part>> half,full;
   Bank(int h,const LowRecord&r,const Basis&O,const set<F>&X,bool include_eight){
      tie(i,j)=labels(h);u=indexof(i);v=indexof(j);
      F maxx{};
      for(auto&x:X){
          Profile t(r,i,j,x);t.limit[6]-=r.p[7]/64;keys.emplace(t.t.x,t.t.y);
          tests.try_emplace(t);
          for(int l=0;l<7;l++)maxx[l]=max(maxx[l],t.limit[l]);
      }
      Low B;B.parity(O,r.E);B.known(r.p);
      vector<Part> small;
      for(int g=0;g<(include_eight?9:8);g++)if(sign(i^j,g)>0){
         RowSearch T(B,i,j,g);
         T.run([&](F x,const Mat&c,int n){
             if(g==8&&n!=0)return;
             int s=size(g)/2;
             Part a;a.row=x;a.h=g;a.n=n;
             a.key.x=s*x[u];a.key.y=s*x[v];
             if(g==8&&!keys.count({a.key.x,a.key.y}))return;
             for(int l=0;l<7;l++){
                a.x[l]=s*x[l]*x[l];
                if(a.x[l]>maxx[l])return;
             }
             a.block.set(c,g,i,j,n);a.key.v=a.block.sum;
             if(g==8)full[a.key].push_back(a);
             else if(!g)small.push_back(a);
             else half[a.key].push_back(a);
         });
      }
      for(int a=0;a<int(small.size());a++)for(int b=0;b<=a;b++){
         auto&x=small[a];auto&y=small[b];
         Part z;z.key=x.key.plus(y.key);z.x=x.x+y.x;
         z.block.row[0]=x.block.row[0];z.block.row[1]=y.block.row[0];
         z.h=-1;z.n=0;half[z.key].push_back(z);
      }
   }

   Profile view(const LowRecord&r,const F&x)const{
       Profile t(r,i,j,x);t.limit[6]-=r.p[7]/64;return t;
   }
   int test(const Profile&t)const{
       int flags=0;
       auto v=full.find(t.t);
       if(v!=full.end())for(auto&a:v->second){
           if(t.ok(a.x)&&symmetric120::compatible(t,a.block.row)){flags=1;break;}
       }
       for(auto&[m,A]:half){
           Key n=t.t.minus(m);if(n<m)continue;
           auto b=half.find(n);if(b==half.end())continue;
           for(auto&x:A)if(t.ok(x.x))for(auto&y:b->second)if(t.ok(x.x+y.x)){
               if(symmetric120::compatible(t,{x.block.row[0],x.block.row[1],
                                     y.block.row[0],y.block.row[1]}))return flags|2;
           }
       }
       return flags;
   }
};

// Necessary restriction at denominator eight on local characters.
bool local(const LowRecord&r,const Signed&a,int l){
    F y{};for(int i=0;i<6;i++)y[i]=2*a.xy[i+6];
    y[6]=r.p[9]/2048;y[7]=32;
    auto c=local_row(column(r,a)),z=local_row(y);
    for(int g=1;g<8;g++)if(sign(g,l^2)>0){
        auto u=c[0].inv(),v=c[g].inv();
        for(int j=0;j<8;j++){
            if(!(c[j]*u-c[g^j]*v).div(8))return false;
            auto a=z[j]*z[0].bar()*u*u.bar(),b=z[g^j]*z[g].bar()*v*v.bar();
            if(!(a-b).div(8))return false;
        }
    }
    return true;
}

struct Restricted {
    Clip C;
    map<pair<Basis,int>,Low> rows;
    map<pair<int,int>,bool> valid;
    map<int,Check> pass;
    map<pair<int,int>,GlobalLists> bank;
    bool test(const vector<Basis>&O,const LowRecord&r,const Signed&a,int l){
        if(!local(r,a,l))return false;
        int id=C.test(r,a,l);
        if(C.status[id]!=0&&C.status[id]!=3)return false;
        auto&E=C.E.at(id);
        auto[p,b]=rows.try_emplace(make_pair(E,r.id));
        if(b)p->second.parity(O.at(r.id),E);
        Low t=p->second;t.saturated(r,a,l);
        if(t.matching(l))return false;
        assert(t.divisible(64));
        assert(pass.try_emplace(id,E).first->second.allowed>>l&1);
        auto[it,fresh]=valid.try_emplace(make_pair(id,a.pos));
        if(!fresh)return it->second;
        t=p->second;t.known(r.p);
        LocalLists v(t,l,r.p[10]/2048);
        auto&g=bank.try_emplace(make_pair(id,l),E,l).first->second;
        for(auto&plan:v.plans){
            bool odd=false;int norm=0;
            for(auto&[s,x,y,h,n]:plan){odd|=(x+y)&1;norm+=s*y*y;}
            if(!odd&&norm==8)continue;
            if(g.passes(plan))return it->second=true;
        }
        return it->second=false;
    }
};

void run(const char*prefixes,const char*src,const char*dst,const char*alternatives){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    uppermom::powers.init();uppermom::cosets.init();
    auto L=catalog(prefixes);auto O=basefour::orders(5,0);
    auto read=[&](auto fn){
        ifstream f(src,ios::binary);assert(f);Signed a;int n=0;
        while(a.read(f)){fn(a);++n;}
        assert(n==207694&&f.eof());
    };
    Energy cost;map<int,set<F>> seen;
    read([&](const Signed&a){
        auto&r=L.at(a.pos-1);
        if(mode(r))seen[a.pos].insert(column(r,a));
    });
    map<pair<int,Basis>,Projective> projects;
    map<pair<int,F>,int> first;
    for(auto&[p,X]:seen){
        auto&r=L.at(p-1);int l=mode(r);
        assert(r.p[11]==-D/2&&cost.proves(r.p,l));
        auto&v=projects.try_emplace(make_pair(l,r.E),r.E,l).first->second;
        Bank Z(l==3?3:9,r,O.at(r.id),X,bool(v.regular));
        for(auto&[t,b]:Z.tests)b=Z.test(t);
        for(auto x:X)first[{p,x}]=Z.tests.at(Z.view(r,x));
    }
    ofstream f(dst,ios::binary),g(alternatives,ios::binary);
    assert(f&&g);
    int left=0;
    set<int>P,I;set<Basis>E;
    Restricted B;map<int,array<int,8>> counts;
    read([&](const Signed&a){
        auto&r=L.at(a.pos-1);int l=mode(r),flag=0;
        if(l){
           flag=first.at({a.pos,column(r,a)});
           if(B.test(O,r,a,l))flag|=4;
           counts[l][flag]++;
           if(!flag)return;
           if(flag&1){
               int sig=projects.at({l,r.E}).regular;
               assert(sig==2||sig==16||sig==32);
               flag|=sig<<2;
           }
        }
        a.write(f);g.put(char(flag));
        P.insert(a.pos);I.insert(r.id);E.insert(r.E);++left;
    });
    f.close();g.close();assert(f&&g);
    cout<<"Profiles "<<projects.size()<<" "<<seen.size()<<" "<<B.C.E.size()<<endl;
    for(auto&[k,n]:counts){
        cout<<"Loss "<<k;for(int x:n)cout<<" "<<x;cout<<endl;
    }
    cout<<"Remaining "<<left<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTILOSSPAIR_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    losspair120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
