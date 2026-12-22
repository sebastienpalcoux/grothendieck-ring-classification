// C++17. Input of oct60energy.py with oct60twosupport.extra() appended.
#define OCT60_MISS_EXTRA
#include "oct60miss.cc"
namespace twosupport1791 {
using namespace gg;
using gain::reduce;
using gain::theta;
using gain::plus;
using gain::div;
const Vec<4> Hgroup={0,1,4,5};

struct Sign{
    int code,mode,neg;
};
map<F,vector<Sign>> possible;
map<F,vector<pair<F,Sign>>> prefix;
set<F> nextDigit;
F projective(F a,int m){
    for(int t:a)if(t&1)return reduce(invodd(t)*a,m);
    assert(false);return {};
}
// At sixteen the last lift after projective reduction at eight is
// a multiplication by one of the representatives of the next kernel.
vector<Sign> classes16(F z){
    vector<Sign> out;
    auto k=prefix.find(projective(z,8));
    if(k!=prefix.end())for(auto& a:k->second)
        if(nextDigit.count(projective(z*a.first,16)))out.push_back(a.second);
    return out;
}
void read(){
    for(auto t:lifts[3])nextDigit.insert(projective(t,16));
    int n;cin>>n;assert(n==504);
    for(int i=0;i<n;i++){
        F z;Sign s;
        cin>>s.code>>s.mode>>s.neg;
        for(int& x:z)cin>>x;
        z=gain::at_one(z);
        for(auto x:lifts[1])for(auto y:lifts[2])
        {
            F v=z*x*y;
            possible[projective(v,8)].push_back(s);
            prefix[projective(v,8)].push_back({inverse(v),s});
        }
    }
    assert(cin);
}
using Moments=array<F,16>;
Moments moment(F a,bool induction=false,bool full=false){
    F t=inverse(a);
    Moments out;
    for(int g=0;g<8;g++){
        F f=expand(a,G[g])*t;
        for(int k=0;k<2;k++,f=f*f){
           F y=plus(f);
           if(induction||full)y=y+expand(y,G[1]);
           if(induction)y=y+(k?-8:8)*f;
           out[2*g+k]=reduce(y,k?32:16);
        }
    }
    return out;
}
Moments combine(const Moments&a,const Moments&b,int sign=1){
    Moments w;
    for(int i=0;i<16;i++)w[i]=reduce(a[i]+sign*b[i],i%2?32:16);
    return w;
}
struct Local {
    set<int> main,paired;
    Moments target;
    struct Option {F z;Moments m;vector<int> codes;};
    vector<Option> half[2];
    void pair_check(int k,int l){
        for(auto& a:half[k])for(auto& b:half[l]){
            if(combine(a.m,b.m)!=target)continue;
            for(int i:a.codes)for(int j:b.codes){
                assert(i==j&&(i==128||i==263));
                paired.insert(i);
            }
            // On a common support the other representative is a signed
            // translate by sigma (possibly followed by theta).
            if(k!=l||a.m!=b.m)continue;
            for(int g:{2,6}){
                F t=projective(expand(a.z,G[g]),16);
                assert(t!=b.z);
            }
        }
    }
    void init(int j,const Basis&A,const vector<F>& Q,bool regularOnly=false){
        assert(!Q.empty());
        target=combine({},moment(Q[0],true),-1);
        for(auto q:Q)assert(combine(target,moment(q,true))==Moments{});
        Basis B=gain::sum_order(A);
        vector<F> L;
        for(int i=0;i<8;i++)L.push_back(mon(i));
        gain::restrict_to(L,B,32);
        for(int i=0;i<8;i++)L.push_back(mon(i,16));
        Basis D=hnf(L);
        // A free H orbit, with odd norm and absolute trace zero.
        auto gen=[&](auto&&self,int i,F z)->void{
            if(i<8){
                assert(D[i][i]<=16);
                for(int l=0;l<16;l+=D[i][i],z=z+D[i])self(self,i+1,z);
                return;
            }
            z=reduce(z,16);
            if(residue(z)!=one||projective(z,16)!=z)return;
            auto it=possible.find(reduce(z,8));
            if(it==possible.end()||moment(z,false,true)!=target)return;
            if(regularOnly){
                for(auto s:classes16(z)){
                    assert(s.code==263&&s.mode==2);
                    main.insert(s.code);
                }
                return;
            }
            for(auto s:it->second){
                assert(s.code==263||(j==18&&(s.code==262||s.code==510)));
                assert(s.mode==(s.code==263?2:s.code==262?1:4));
                main.insert(s.code);
            }
        };
        gen(gen,0,F{});
        if(regularOnly)return;
        // Two H orbits, each with tau acting by the negative sign.
        for(int d=0;d<65536;d++){
            F z{};for(int i=0;i<4;i++)z[2*i+1]=(d>>(4*i))&15;
            if(residue(z)!=one||projective(z,16)!=z)continue;
            auto it=possible.find(reduce(z,8));
            if(it==possible.end())continue;
            int k=0;
            for(auto& b:B)if(rem(pairing(z,b),32)){
                k=1;if(rem(pairing(z,b),16)){k=2;break;}
            }
            if(k==2)continue;
            Option a{z,moment(z),{}};
            for(auto s:it->second)if(s.neg){
                if(s.code==128||s.code==263)assert(s.mode==(s.code==128?1:2));
                a.codes.push_back(s.code);
            }
            if(a.codes.empty())continue;
            for(int i=k;i<=1;i++)half[i].push_back(a);
        }
        for(int k=0;k<=1;k++)for(int l=k;l<=1;l++)pair_check(k,l);
        assert(main.count(263));
        assert(paired==set<int>({128,263}));
    }
};
using R=Vec<10>; // 2*(Re,Im) and a,b

// Real and imaginary parts on the four powers of sigma, then a and b.
R row(Gs c,int a,int b){
 R r{};for(int j=0;j<8;j+=2){r[j]=c[j].a;r[j+1]=c[j].b;}r[8]=a;r[9]=b;return r;
}
Gs rot(const R&r){
 Gs c;for(int i=0;i<8;i+=2){c[i]={r[i],r[i+1]};c[i+1]=c[i].inv();}return c;
}
R change(R x,int g,int eps){
 R y{};
 for(int i=0;i<8;i+=2){int k=dd[i][g];y[i]=x[k&6];y[i+1]=k&1?-x[(k&6)+1]:x[(k&6)+1];}
 int a=x[8],b=x[9];for(int k=0;k<g/2;k++){swap(a,b);a*=eps;}
 if(g%2){a=-a;b=-b;}
 y[8]=a;y[9]=b;
 for(auto v:y)if(v){if(v<0)for(auto&z:y)z=-z;break;}
 return y;
}
D5 cost(R r){
 return {(r[0]-r[4])*(r[0]-r[4])+(r[2]-r[6])*(r[2]-r[6]),
 (r[0]-r[2]+r[4]-r[6])*(r[0]-r[2]+r[4]-r[6]),(r[1]+r[3]+r[5]+r[7])*(r[1]+r[3]+r[5]+r[7]),
 (r[1]-r[5])*(r[1]-r[5])+(r[3]-r[7])*(r[3]-r[7]),(r[1]-r[3]+r[5]-r[7])*(r[1]-r[3]+r[5]-r[7])};
}
Gs rat(Gs c){
 Gs v;for(int j=0;j<8;j++)v[j]=ratio(c[j],c[0]);return v;
}
struct Pack{
 int n=0;D5 cap{};int mix=0;Ga l{},m{};
 vector<R> cells;
 Pack()=default;
 void add(R x){
   cells.push_back(x);int a=x[8],b=x[9];
   Ga q{x[0],x[1]};l=l+q*a;m=m+q*b;
   n+=a*a;mix+=a*b;
   D5 c=cost(x);for(int i=0;i<5;i++)cap[i]+=c[i];
 }
};
struct Basic{
 int eps;Gs c0;D5 cap;Ga l{},m{};
 Basic(const Regular&w,const Z&z,int sign=-1):eps(sign),c0(w.a[0]),cap(shells(z,32)[0].cost){
    l=c0[0]-c0[1]+(c0[4]-c0[5])*eps;
    m=c0[2]-c0[3]+(c0[6]-c0[7])*eps;
 }
 bool scale(R r){
    int y=r[0]*r[0]+r[1]*r[1];
    int vx=y&-y;
    for(int l=8;l<10;l++)if(r[l]&&vx>=r[l]*r[l]*64)return false;
    return true;
 }
 template<class Use>void gen(const vector<const Orbit*>&v,Use func){
    vector<Pack> p;
    for(auto u:v)for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++){
       if(!a&&!b)continue;
       // The original enumeration chooses the largest signed C row.
       R x=row(u->rows.front(),a,b);
       if(!scale(x))continue;
       set<R> orb;for(int g=0;g<8;g++)orb.insert(change(x,g,eps));
       if(any_of(orb.begin(),orb.end(),[&](auto&r){return equal(r.begin(),r.begin()+8,x.begin())&&r<x;}))continue;
       if(orb.size()*(a*a+b*b)>8)continue;
       Pack q;for(auto t:orb)q.add(t);
       if(below(q.cap,cap)&&q.n<=4)p.push_back(q);
    }
    auto rec=[&](auto&&self,Pack& t,int k)->void{
       if(t.n==4){
          if(!t.mix&&!(t.l-l).norm()&&!(t.m-m).norm())func(t);return;
       }
       for(int j=k;j<(int)p.size();j++)if(t.n+p[j].n<=4&&below(p[j].cap,minus5(cap,t.cap))){
          Pack u=t;for(auto r:p[j].cells)u.add(r);self(self,u,j);
       }
    };
    Pack q;rec(rec,q,0);
 }
 // 4 times the rows of W on induction
 vector<R> all(const Pack&p){
    auto cells=p.cells;
    for(int i=0;i<8;i++){
       Gs c;for(int j=0;j<8;j++)c[j]=c0[dd[i][j]];
       auto X=[&](int t){int j=dd[i][t];return j==0?3:j==1?1:j==4?-eps:j==5?eps:0;};
       cells.push_back(row(c,X(0),X(2)));
    }
    return cells;
 }
 int test(const Pack&p){
    auto a=all(p);
    vector<Gs> y;for(auto&r:a)y.push_back(rat(rot(r)));
    int n=int(a.size());
    for(int k=1;k<8;k++){
        Ga t{},u{},v{},s{},r{},z{};
        for(int h=0;h<n;h++){
           int x=a[h][8],b=a[h][9];auto p=y[h][k].red(32),q=p*p;
           t=t+p*(x*x);u=u+p*(x*b);v=v+p*(b*b);
           s=s+q*(x*x);r=r+q*(x*b);z=z+q*(b*b);
        }
        if(!t.zero(16)||!u.zero(16)||!v.zero(16))return 1;
        auto corr=[&](int g){auto f=y[n-8+g][k].red(32);return f*f*16;};
        if(!(s-corr(0)).zero(32)||!r.zero(32)||!(z-corr(2)).zero(32))return 2;
    }
    for(int k=1;k<8;k++)for(int j=k;j<8;j++){
        Ga t{},u{},v{};
        for(int h=0;h<n;h++){
           int x=a[h][8],b=a[h][9];auto p=(y[h][k]*y[h][j]).red(16);
           t=t+p*(x*x);u=u+p*(x*b);v=v+p*(b*b);
        }
        if(!t.zero(16)||!u.zero(16)||!v.zero(16))return 3;
    }
    return 0;
 }
};
int modes(const Pack&p){
    int counts[3]={},inter=0;
    bool free=true,trans=true;
    set<R> cells;
    for(auto r:p.cells)if(r[8]){
        if(r[8]<0)for(int&v:r)v=-v;
        assert(r[8]==1);
        cells.insert(r);
        auto n=r[0]*r[0]+r[1]*r[1];
        int v=n&-n;
        assert(v==1||v==4);
        counts[v==4]++;
        inter+=abs(r[9]);
        int stabilizer=0;
        R y=change(r,0,-1);
        for(int h:Hgroup)if(change(r,h,-1)==y)stabilizer|=1<<h;
        assert(stabilizer==1||stabilizer==3);
        if(stabilizer!=1)free=false;
        if(stabilizer==1)trans=false;
    }
    assert(counts[0]+counts[1]==4);
    assert(!inter||inter==4);
    if(free){
        assert(!inter&&!counts[1]&&cells.size()==4);
        return 1;
    }
    assert(trans);
    if(inter){
        assert(counts[1]==0||counts[1]==4);
        return 4;
    }
    assert(counts[1]==0||counts[1]==2);
    if(cells.size()==2){
        assert(counts[1]==0);
        return 3;
    }
    assert(cells.size()==4);
    return 2;
}
template<class Action>void run(Action action){
    read();
    map<int,Local> tests;
    int n=0,n12=0,odd=0,stats[8]={};
    miss1791::run([&](int j,const Basis&H,const Z&z,int mask,
                transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss){
        int signs=0;
        if(z[N+2]==-P&&z[N+3]==0&&z[N+4]==-P){
            n++;
            if(!tests.count(j))tests[j].init(j,H,v.q);
            auto& L=tests.at(j);
            Basic b(e.w,z);
            int tag=0;
            b.gen(p[0].rows,[&](const Pack&r){
                if(b.test(r))return;
                int m=modes(r);stats[m]++;tag|=m;
            });
            assert(tag&1);
            signs=8;
            if(j!=18||!z[T+1])signs|=5;
            if(j!=18&&(!(tag&2)||!L.paired.count(128)))signs|=2;
            if(signs&2)n12++;
            if(signs&4)odd++;
        }
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(n==500&&tests.size()==19&&n12==148&&odd==470);
    assert(stats[1]==3432&&stats[2]==1856&&stats[3]==732&&stats[4]==632);
    cout<<"Support "<<n<<" "<<tests.size()<<" "<<n12<<" "<<odd<<" "<<stats[1]<<" "<<stats[2]<<" "<<stats[3]<<" "<<stats[4]<<endl;
}
}
#ifndef OCT60_TWOSUPPORT_EXTRA
int main(){
    wide::init();
    energy1791::read();
    twosupport1791::run([](auto&&...){});
}
#endif
