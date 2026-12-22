// Class 1791 at h=16. One pass over all orders and projected spectra.
#include "verification.hpp"
#include <algorithm>
#include <numeric>

#define OCT60_FIXED_EXTRA
#define OCT60_ANGLE_EXTRA
#define OCT60_REGULAR_EXTRA
#include "oct60fixed.cc"
#include "oct60scan.hpp"
#include "oct60angle.cc"
#include "oct60regular.cc"
namespace transfer {
using namespace gg;
using angle60::Row;
// Integral triangular reduction for subgroup membership modulo a power of two.
template<size_t n,int md> struct Span {
    using A=array<int,n>;
    array<A,n> b{};
    bool member(A v,bool adjoin=false){
        for(int i=0;i<int(n);i++){
            v[i]=rem(v[i],md);
            if(!v[i])continue;
            int x=v[i]&-v[i],p=b[i][i];
            if(!p||x<p){
                if(!adjoin)return false;
                int c=rem(invodd(v[i]/x),md);
                for(int j=i;j<int(n);j++)v[j]=rem(ll(v[j])*c,md);
                swap(v,b[i]);
                if(!p){
                    if(x==1)return true;
                    for(int j=i;j<int(n);j++)v[j]=rem(ll(b[i][j])*(md/x),md);
                    continue;
                }
                p=x;
            }
            int c=v[i]/p;
            for(int j=i;j<int(n);j++)v[j]=rem(v[j]-ll(c)*b[i][j],md);
        }
        return true;
    }
};
const Basis powers={F{1,1,1,1},F{0,0,0,0,0,0,-1},F{2,1,2,2},F{0,0,0,0,0,-1,-3,1},
                    F{7,2,6,6},F{0,0,0,0,-1,-6,-11,4},F{27,5,21,20},F{0,0,0,0,-7,-28,-42,15}};
struct Goal {
    set<F> out;
    bool needed=true;
    Goal(const Basis&H){
        using namespace gain;
        Basis A=sum_order(H);
        if(fixed60::classes(A,false)>=2){needed=false;return;}
        vector<F> B;
        for(int i=0;i<4;i++)B.push_back(s*powr(Y,i));
        restrict_to(B,A,32);
        for(int m=0;m<65536;m++){
            F a{};for(int i=0;i<4;i++)a=a+((m>>(4*i))&15)*B[i];
            if(gain::div(gain::plus(a),8))continue;
            F t=expand(a,powers);
            F z=invodd(3)*(s*a);
            if(gain::div(z,2))for(int&v:z)v/=2;
            F n=z*theta(z);
            n=n*expand(n,G[2]);
            int b=residue(z)==F{}?4:1;
            assert(n[0]%b==0&&(n[0]/b)%2==1);
            int r=rem(n[0]/b,8);
            if(r==5||r==7)out.insert(reduce(t,16));
        }
        assert(!out.empty());
    }
};
F coords(const Gs&v){
    F t{};
    for(int j=0;j<4;j++){int i=(8-2*j)%8;t[j]=v[i].a;t[j+4]=v[i].b;}
    return t;
}
F anti(F a){
    F t{};
    bool fixed=true;
    for(int i=0;i<8;i++){
        int b=(i<4?-1:1)*a[i^2];
        if(a[i]!=b)fixed=false;
        t[i]=a[i]+b;
    }
    return fixed?a:t;
}
// Collect the linear and quadratic induction constraints in sixteen coordinates.
using Features=Vec<16>;
Features features(const Gs& w){
    Features v{};
    for(int l=0;l<4;l++){
        Ga a=w[2*l],b=a*a;
        assert((a.inv()-w[2*l+1]).zero(4096));
        v[l]=a.a;v[l+4]=a.b;v[l+8]=b.a;v[l+12]=b.b;
    }
    return v;
}
struct Fast {
    static constexpr int m=2048;
    Span<16,m> eq;
    void constrain(const Features&v){
       for(int g=0;g<8;g++){
          Features b;
          for(int i=0;i<16;i++)b[i]=v[(i&12)|((i+g/2)&3)]*((i&4)&&(g&1)?-1:1);
          eq.member(b,true);
       }
    }
    Fast(const Regular&w){
        assert(w.m==m);
        for(int k=1;k<=2;k++)for(int parity=0;parity<=1;parity++){
            int mask=parity?w.ms[k]&w.ms[k-1]:w.ms[k];
            for(const auto&u:testbasis[mask]){
                Gs b=w.actrow(u,k),c{};
                if(parity)c=w.actrow(u,k-1);
                for(int j=0;j<8;j++){
                   Features re{},im{};
                   for(int h=0;h<8;h++){
                      int l=h/2,t=h%2?-1:1;
                      auto add=[&](Ga a,int off){
                        re[l+off]+=a.a;re[l+off+4]-=t*a.b;
                        im[l+off]+=a.b;im[l+off+4]+=t*a.a;
                      };
                      Ga h0=w.a0[h];
                      add((((b[h]*w.a[k][dd[h][j]].inv()).red(m)*h0).red(m))*(parity?1:2),0);
                      if(parity)add((((c[h]*w.a[k-1][dd[h][j]].inv()).red(m)*(h0*h0).red(m)).red(m))*(-1),8);
                   }
                   if(parity&&k==2)for(int i=0;i<16;i++)re[i]+=im[i];
                   else constrain(im);
                   constrain(re);
                }
            }
        }
    }
    bool accepts(const Features&x)const{
       for(const auto&b:eq.b){
          int s=0;
          for(int i=0;i<16;i++)s+=b[i]*x[i];
          if(rem(s,m))return false;
       }
       return true;
    }
};

struct Evaluator{
    Goal goal;
    angle60::Engine e;vector<Features> vec;
    vector<const Row*> good;
    Z last{};Regular w;
    Evaluator(const Basis&H,const D5&cap):goal(H),e(H,cap){
        last.fill(-10000);for(auto&r:e.rows)vec.push_back(features(r.orbit.rows[0]));
    }
    void update(const Z&z){
        if(!equal(z.begin()+N,z.begin()+30,last.begin()+N)){
            last=z;assert(w.setup(z,5));
            good.clear();
            Fast f(w);
            for(size_t i=0;i<e.rows.size();i++){
                bool ok=f.accepts(vec[i]);
#ifdef COMPARE_SLOW
                assert(ok==accepts(e.rows[i].orbit,w));
#endif
                if(ok)good.push_back(&e.rows[i]);
            }
        }
    }
    int test(const Z&z){
        update(z);
        auto sh=shells(z,32);
        if(sh[0].cost[0]<0)return -1;
        int mask=0;
        for(int k:{6,2,3,4,5,0,1}){
           D5 cap=sh[k].cost;
           if(k>0&&cap==D5{})continue;
           if(k==6)for(int&v:cap){if(v&1)return -1;v/=2;}
           Span<5,16384> sums;
           Span<8,16> target;
           bool seek=goal.needed&&(cap[0]||!k);
           if(seek&&!k)for(int g=0;g<8;g++){
              Gs v;for(int i=0;i<8;i++)v[i]=w.a[0][dd[i][g]];
              target.member(anti(coords(v)),true);
           }
           bool enough=sums.member(cap);
           for(auto*r:good){
              if(!below(r->orbit.cost,cap))continue;
              if(seek)for(auto&v:r->orbit.rows)target.member(anti(coords(v)),true);
              if(enough)continue;
              if(!sums.member(r->orbit.cost)){
                  sums.member(r->orbit.cost,true);enough=sums.member(cap);
                  if(enough&&!seek)break;
              }
           }
           if(!enough)return -1;
           if(seek)for(auto&a:goal.out)if(target.member(a)){mask|=1<<k;break;}
        }
        return goal.needed?mask:128;
    }
    int pairs(const Z&z){
        if(z[V+1]!=P||z[R+1]||(z[V]!=P&&z[V]))return 0;
        update(z);
        return e.status(z,regular60::pure(z)?2:1,&good);
    }
};
}
namespace wjoint {
using namespace gg;
using Joint=array<int,40>;
using Block=array<Joint,40>;
struct Space{
    Block W{};
    Space(){for(int i=0;i<40;i++)W[i][i]=1;}
    void impose(const Joint& c,int m){
        int k=-1,p=m;Joint a{};
        for(int i=0;i<40;i++){
            ll x=0;for(int j=0;j<40;j++)x+=ll(c[j])*W[i][j];
            int u=a[i]=rem(x,m);if(u&&(u&-u)<p){p=u&-u;k=i;}
        }
        if(k<0)return;
        int r=invodd(a[k]/p);
        for(int&x:W[k])x=rem(ll(x)*r);
        for(int i=0;i<40;i++)if(i!=k&&a[i])for(int j=0;j<40;j++)W[i][j]=rem(W[i][j]-ll(a[i]/p)*W[k][j]);
        for(int&x:W[k])x=rem(ll(x)*(m/p));
    }
    void trtest(F a,F b,F c,F d,F e,int m) {
        Joint x{};int k=0;
        for(F y:{a,b,c,d,e}){
            for(int i=0;i<8;i++)x[k++]=dot(y*mon(i),tr);
        }
        impose(x,m);
    }
    void init(Basis H){
        F z{};
        for(auto&g:G)for(auto&h:H){
            F a=expand(h,g),b=expand(a*a,G[3]),c=expand(b*b,G[3]);
            trtest(a,z,z,z,z,32);
            trtest(z,a,z,z,z,32);
            trtest(z,z,a,z,z,32);
            trtest(z,z,z,a,z,32);
            trtest(b,-1*a,z,z,z,64);
            trtest(c,b,-2*a,z,z,128);
            trtest(c,-1*b,z,-2*a,z,128);
        }
        for(int k=0;k<8;k++){
           Joint r{};r[32+k]=1;impose(r,16);
           for(int i=0;i<8;i++)r[32+i]=(i%2?s*mon(i):mon(i))[k];
           impose(r,32);
        }
        trtest(one,-1*one,z,z,z,mod);trtest(one,z,-1*one,z,z,mod);
        trtest(one,z,z,z,-1*one,mod);trtest(z,z,z,one,z,mod);
    }
    void strict(int k){
        for(int j=0;j<8;j++){
           Joint r{};
           for(int i=0;i<8;i++){
               r[k*8+i]=(pi*mon(i))[j];
               if(k==2)r[24+i]=(pi*s*mon(i))[j];
           }
           impose(r,2);
        }
    }
    void relation(int d,Vec<5> v){
        Basis Q{};
        for(int i=0;i<8;i++){
            F b{};
            const int mult=(d==0||d==3)?2:1;
            for(int j=0;j<8;j++){
                int c=four(d+1,j);assert(c%mult==0);
                b=b+(c/mult)*G[j][i];
            }
            Q[i]=b;
        }
        for(int j=0;j<8;j++){
           Joint r{};
           for(int l=0;l<5;l++)for(int i=0;i<8;i++)r[8*l+i]=rem(ll(v[l])*Q[i][j]);
           impose(r,mod);
        }
    }
    bool survives(const vector<F>&q)const {
        transfer::Span<9,64>A;
        for(auto&r:W){
            Vec<9>t{};
            for(int i=0;i<8;i++){t[i]=4*r[i];t[8]+=r[i]*tr[i];}
            A.member(t,true);
        }
        for(auto&x:q){
            Vec<9>t{};t[8]=32;for(int i=0;i<8;i++)t[i]=4*x[i];
            if(A.member(t))return true;
        }
        return false;
    }
};
using G5=array<Vec<5>,5>;
// Solve the nullspace of the real symmetric 5-column Gram matrix.
vector<Vec<5>> kernel(int d,const Z&z){
    int t=z[T+d],r=z[R+d],v=z[V+d],n=z[N+d],m=z[B+d];
    int u=d<2?2*t-v:t,b=d<2?u-n:u+n,l=P-u-b;
    assert(l>=0&&t%4==0&&(t+r)%2==0);
    G5 A;
    if(d<2)A={Vec<5>{(t+r)/2,r,r,0,r}, {r,u,v,0,v},{r,v,u+b,0,n},{0,0,0,l,m},{r,v,n,m,P}};
    else A={Vec<5>{u/4,0,0,r,-r}, {0,b,0,-v,-v},{0,0,l,0,-m},{r,-v,0,u+b,n},{-r,-v,-m,n,P}};
    G5 K=A;
    for(auto&v:A){
        int h=0;for(int a:v)h=gcd(h,a);
        if(h>1)for(int&a:v)a/=h;
    }
    for(int i=0;i<5;i++){
        if(!A[i][i]){
            for(int j=0;j<5;j++)assert(!A[i][j]);
            continue;
        }
        for(int j=0;j<5;j++)if(j!=i&&A[j][i]){
           array<ll,5> q;ll f=0;
           for(int k=0;k<5;k++){
               q[k]=ll(A[j][k])*A[i][i]-ll(A[j][i])*A[i][k];f=gcd(f,q[k]);
           }
           for(int k=0;k<5;k++){
               ll u=f?q[k]/f:0;assert(abs(u)<10000000);A[j][k]=int(u);
           }
        }
    }
    vector<Vec<5>> out;
    for(int i=0;i<5;i++)if(!A[i][i]){
        ll c=1;for(int j=0;j<5;j++)if(A[j][j]&&A[j][i]){c=lcm(c,ll(A[j][j]));assert(c<10000000);}
        Vec<5> y{};y[i]=int(c);
        for(int j=0;j<5;j++)if(A[j][j])y[j]=int(-ll(A[j][i])*c/A[j][j]);
        for(int j=0;j<5;j++){
            ll t=0;for(int k=0;k<5;k++)t+=ll(K[j][k])*y[k];assert(!t);
        }
        out.push_back(y);
    }
    return out;
}
struct Vacuum {
    vector<F> q;Space base;map<vector<int>,bool> memo;
    explicit Vacuum(Basis H){
       F u=gain::at_one(::U.at(1791));
       auto rec=[&](auto&self,F a,int p)->void{
          if(!::test(H,a,2<<p))return;
          if(p<4){
             for(auto b:lifts[p])self(self,a*b,p+1);
             return;
          }
          F b=inverse(a);
          for(auto&g:G)if(!contains(H,expand(a,g)*b))return;
          q.push_back(a);
       };
       rec(rec,u,1);assert(!q.empty());base.init(H);
    }
    bool test(const Z&z){
       gg::Regular w;assert(w.setup(z,5));
       int strict=0;for(int i:{1,2})if(!(w.a[i][0].norm()&1))strict|=1<<i;
       auto key=vector<int>{strict};
       for(int i=0;i<5;i++)for(auto&v:kernel(i,z)){key.push_back(i);key.insert(key.end(),v.begin(),v.end());}
       if(auto p=memo.find(key);p!=memo.end())return p->second;
       Space a=base;
       for(int i:{1,2})if(strict>>i&1)a.strict(i);
       for(int j=1;j<int(key.size());j+=6){
          Vec<5>v{};copy_n(key.begin()+j+1,5,v.begin());
          a.relation(key[j],v);
       }
       bool ok=a.survives(q);
       return memo[key]=ok;
    }
};
}
namespace wide {
using namespace gg;
using gain::div;
struct Test {
    vector<Z> cols;
    wjoint::Vacuum vacuum;
    Vec<5> missing{};
    explicit Test(Basis H):vacuum(H){
        for(F a:vacuum.q){
            F u=a+expand(a,G[1]),v=a-expand(a,G[1]);
            F b=u+expand(u,G[4]),c=v+expand(v,G[4]);
            missing[0]|=div(u-expand(u,G[4]),32);
            missing[1]|=div(b-expand(b,G[2]),32);
            missing[2]|=div(c+expand(c,G[2]),32);
            missing[3]|=div(v-expand(v,G[4]),32);
            missing[4]|=div(c-expand(c,G[2]),32);
        }
    }
    void operator()(const Basis&,const Regular&,const Z&z,array<ll,12>&){
        if(z[R]==P)return;
        for(int i=0;i<5;i++)if(!missing[i]&&z[T+i]+(i<2?z[R+i]:0)==0)return;
        cols.push_back(z);
    }
};
struct Totals{
    Vec<6> tuples{},orders{};
    void update(const Vec<6>&t){
        for(int i=0;i<6;i++){tuples[i]+=t[i];orders[i]+=t[i]>0;}
    }
};
void init(){
    for(int i=0;i<7;i++)for(int&v:fu[i])cin>>v;
    for(int i=0;i<10;i++){int j;cin>>j;for(int&v : ::U[j])cin>>v;}
    assert(cin&&::U.size()==10);
    setup();gain::setup_classes();fixed60::read();solve(1791,0,1);
    inputs();field();setupstable();assert(cin);
}
template<class Action>
Totals run(Action action){
    int i=0,j=0;
    const set<int> skip={39,43,47,57,63,65,73,74};
    Totals out;
    for(auto& [H,codes]:orders)if(index2(H)==16){
        i++;if(gain::test_order(H)==4)continue;
        int u=j++;if(skip.count(u))continue;
        Test a(H);
        oct60scan::run(H,a);
        if(a.cols.empty())continue;
        D5 cap{};
        for(auto&z:a.cols){
            auto sh=shells(z,32);
            if(sh[0].cost[0]<0)continue;
            for(int k=0;k<7;k++)for(int h=0;h<5;h++)
                cap[h]=max(cap[h],sh[k].cost[h]/(k==6?2:1));
        }
        transfer::Evaluator e(H,cap);
        Vec<6> tally{};
        for(auto&z:a.cols){
            tally[0]++;
            if(!a.vacuum.test(z))continue;
            tally[1]++;
            int w=e.test(z);
            if(w<0)continue;
            tally[2]++;
            if(!w)continue;
            tally[3]++;
            int p=e.pairs(z);
            if(p==1)continue;
            tally[4]++;
            if(p)continue;
            tally[5]++;
            action(u,H,z,w,e,a.vacuum);
        }
        out.update(tally);
    }
    assert(i==379&&j==75);
    return out;
}
}
#ifndef OCT60_WIDE_EXTRA
int main(){
    wide::init();
    auto t=wide::run([](int,const Basis&,const gg::Z&,int,transfer::Evaluator&,wjoint::Vacuum&){});
    for(auto row:{t.tuples,t.orders}){
        for(auto n:row)cout<<n<<" ";
        cout<<"\n";
    }
}
#endif
