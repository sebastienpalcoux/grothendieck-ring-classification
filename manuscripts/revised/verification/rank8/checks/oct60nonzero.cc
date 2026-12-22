// Projective unit sieve at conductor 60. Compile in C++17 with assertions.
#include "verification.hpp"
#include <numeric>
#include <unordered_map>
#define OCT60_SEVEN_EXTRA
#include "oct60seven.cc"

namespace nonzero60 {
using E=Vec<7>;
using Form=array<ll,8>;
F base[16],unit[7],s,Y0,t;
Form form[3][16];
template<class V>void read(V&x){for(auto&c:x)cin>>c;assert(cin);}
uint32_t projective(F v){
    int inv=0;
    for(int x:v)if(x&1){inv=invodd(x);break;}
    assert(inv);
    uint32_t y=0;
    for(int i=7;i>=0;i--)y=y*16+rem(ll(v[i])*inv,16);
    return y;
}
set<uint32_t> targets;
struct Nonzero {
    int nc=0;
    void operator()(const Basis&,const gg::Regular&,const gg::Z& z,array<ll,12>&){
        if(z[gg::R]==gg::P)return;
        for(int i=0;i<2;i++)if(!z[gg::T+i]&&!z[gg::R+i])return;
        for(int i=2;i<5;i++)if(!z[gg::T+i])return;
        nc++;
    }
};
void collect(int j,const Basis& A){
    F q=::U.at(1670);
    while(residue(q)!=one)q=q*generator;
    set<uint32_t> found;
    auto visit=[&](auto&&self,F a,int n)->void{
        if(!test(A,a,2<<n))return;
        if(n<4){for(F v:lifts[n])self(self,a*v,n+1);return;}
        F inv=inverse(a);
        for(auto& g:G)if(!contains(A,expand(a,g)*inv))return;
        found.insert(projective(a));
        uint32_t k=projective(a);
        for(auto& g:G)k=min(k,projective(expand(a,g)));
        targets.insert(k);
    };
    visit(visit,q,1);
    Nonzero p;oct60scan::run(A,p);
    cout<<j<<" "<<found.size()<<" "<<p.nc<<endl;
}
// All multiplications below are over the indicated residue ring.
F mul(const F&a,const F&b,int p){
    ll z[15]={};
    for(int i=0;i<8;i++)for(int j=0;j<8;j++)z[i+j]+=ll(a[i])*b[j];
    for(int i=14;i>=8;i--){
       z[i-2]+=z[i]*7;z[i-4]-=z[i]*14;z[i-6]+=z[i]*8;z[i-8]-=z[i];
    }
    F c;for(int i=0;i<8;i++)c[i]=z[i]%p;
    return c;
}
ll inner(F x,F y){ll v=0;for(int k=0;k<8;k++)v+=ll(x[k])*y[k];return v;}
F normalize(Form a,int p){
    ll g=0;for(auto x:a)g=gcd(g,x);
    assert(g);
    F v;for(int i=0;i<8;i++)v[i]=(a[i]/g)%p;
    return v;
}
struct Prime {int p;E per;};
constexpr Prime list[]={
{31,{15,8,2,15,15,16,16}},
{11,{5,5,5,60,60,6,6}},
{5,{5,3,5,5,5,5,5}},
{61,{15,15,3,30,30,15,15}},
{3,{2,3,3,12,12,5,5}},
{241,{60,15,30,120,120,120,120}},
{181,{45,5,45,90,90,90,90}},
{19,{9,5,5,180,180,9,9}},
{9,{6,9,3,36,36,15,15}},
{2161,{20,270,270,1080,1080,1080,1080}},
{541,{45,135,27,270,270,270,270}},
{27,{18,27,9,108,108,45,45}},
{8641,{180,1080,27,2160,2160,2160,2160}},
};
constexpr int N=sizeof(list)/sizeof(Prime);
constexpr E r16={6,4,2,60,60,8,8},r32={12,8,4,120,120,16,16};
struct Step {
    int p;
    E per,last;
    vector<F> powers[7],weights[3][16];
    vector<E> delta;
    ll count[2]={};
    F eval(E n)const{
        F v=one;
        for(int i=0;i<7;i++)v=mul(v,powers[i][n[i]%per[i]],p);
        return v;
    }
    void shifts(E old,E v,int i){
        if(i<7){
            for(v[i]=0;v[i]<last[i];v[i]+=old[i])shifts(old,v,i+1);
            return;
        }
        delta.push_back(v);
        auto q=eval(v);Basis h;
        for(int j=0;j<8;j++)h[j]=mul(q,mon(j),p);
        for(int l=0;l<3;l++)for(int k=0;k<16;k++){
            F f{},w=normalize(form[l][k],p);
            for(int j=0;j<8;j++)f[j]=inner(h[j],w)%p;
            weights[l][k].push_back(f);
        }
    }
    void init(int m,E period,E old,bool need=true){
        p=m;per=period;
        assert(p>0&&p<=8641);
        for(int i=0;i<7;i++){
            last[i]=lcm(old[i],per[i]);
            F v=one,b=mul(unit[i],unit[i],p);
            for(int a=0;a<per[i];a++){
                powers[i].push_back(v);v=mul(v,b,p);
            }
            assert(gcd(v[0],p)==1);
            for(int j=1;j<8;j++)assert(!v[j]);
        }
        if(need)shifts(old,{},0);
    }
} W[N],a16,a32;
bool valid32(int k,E a,int mode){
    F b=mul(base[k],a32.eval(a),32);
    if(rem(inner(b,t),64)!=32)return false;
    if(!mode)return !rem(inner(mul(b,s,32),t),64);
    F c=mul(b,Y0,32);
    return !rem(inner(c,t),64)&&!rem(inner(mul(c,unit[0],32),t),64);
}
ll early[2]={};
void search(int k,E a,int i,int mode){
    if(i==6){
        E b=a;b[2]+=W[i-1].last[2];
        if(!valid32(k,a,mode)&&!valid32(k,b,mode))return;
        early[mode]++;
    }
    if(i==N)return;
    auto& S=W[i];F b=S.eval(a);
    const auto& f=S.weights[mode][k];
    for(int j=0;j<int(f.size());j++)if(!(inner(b,f[j])%S.p)){
        if(mode&&inner(b,S.weights[2][k][j])%S.p)continue;
        S.count[mode]++;
        E c;for(int h=0;h<7;h++)c[h]=a[h]+S.delta[j][h];
        search(k,c,i+1,mode);
    }
}
// Match the first four exponents to the last three modulo sixteen.
unordered_map<uint32_t,vector<pair<int,E>>> lefts;
ll start_count=0;
void initial(E a,int i){
    if(i==4){
        F b=a16.eval(a);
        for(int k=0;k<16;k++)lefts[projective(mul(base[k],b,16))].push_back({k,a});
        return;
    }
    if(i==7){
        E b=a;
        for(int j=4;j<7;j++)b[j]=r16[j]-a[j];
        F inv=a16.eval(b);
        for(auto t:targets){
            F c;for(int j=0;j<8;j++)c[j]=(t>>(4*j))&15;
            auto it=lefts.find(projective(mul(c,inv,16)));
            if(it==lefts.end())continue;
            for(auto [k,v]:it->second){
                for(int j=4;j<7;j++)v[j]=a[j];
                assert(projective(mul(base[k],a16.eval(v),16))==t);
                start_count++;
                search(k,v,0,0);search(k,v,0,1);
            }
        }
        return;
    }
    for(a[i]=0;a[i]<r16[i];a[i]++)initial(a,i+1);
}
void lastthree(E a,int i){
    if(i==7){initial(a,7);return;}
    for(a[i]=0;a[i]<r16[i];a[i]++)lastthree(a,i+1);
}
void check(){
    seven60::init();int j=0;
    set<int> which={4,5,6,11,45,59,65};
    for(auto& [A,S]:orders)if(index2(A)==16){
        if(which.count(j))collect(j,A);
        j++;
    }
    assert(j==73);
    for(F&v:base)read(v);
    for(F&v:unit)read(v);
    read(s);read(Y0);read(t);
    for(auto& row:form)for(auto& f:row)read(f);
    a16.init(16,r16,r16,false);a32.init(32,r32,r32,false);
    for(int i=0;i<N;i++)W[i].init(list[i].p,list[i].per,i?W[i-1].last:r16);
    for(int i=0;i<7;i++)assert(((i==2?2:1)*W[5].last[i])%r32[i]==0);
    initial({},0);lastthree({},4);
    cout<<targets.size()<<" "<<start_count<<endl;
    for(int i=0;i<N;i++){
        auto& S=W[i];cout<<S.p<<" "<<S.count[0]<<" "<<S.count[1]<<endl;
        if(i==5)cout<<32<<" "<<early[0]<<" "<<early[1]<<endl;
    }
    assert(!W[N-1].count[0]&&!W[N-1].count[1]);
}
}
int main(){nonzero60::check();}
