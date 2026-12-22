// C++17. Keep assertions enabled. Run next to octmultispectral.txt.
#define OCTMULTIPAIR_INCLUDE
#include "octmultipair.cc"
namespace cross120 {
using namespace pairs120;
// x,y,t,h, optionally r_1,...,r_7, at scale 10000.
constexpr ll rows[][11]={
  {10000,714,0,-354},
  {15000,7500,10000,-3712},
  {15000,15000,10000,-3712},
  {18750,18750,10000,1326},
  {39231,9231,10000,-4569},
  {97569,174068,50905,10303,9142,5472,10177,9982,9003,9511,17144},
  {107284,231295,56718,-23128,3955,8368,8190,15061,5562,16423,15193},
  {127963,70404,69432,-13317,5392,10057,6029,9162,9589,18433,11374},
  {132209,94068,73036,-28738,5806,7178,9116,16040,5228,15467,13317},
  {142803,96808,76885,-30746,7328,5710,9100,9283,9843,9511,19479},
  {147211,107890,76885,-31201,6704,10196,7187,9593,8086,19554,9874},
  {149249,111287,73036,-30314,6288,10717,7225,9699,7702,20895,9874},
  {151845,241199,76249,-31431,6398,10923,7486,9295,7552,20506,9874},
  {205999,101849,63709,-29052,7262,6887,10117,8284,9052,9511,19659},
};
vector<Form> lower,purity;
void init(){
    for(auto& row:rows){
        auto x=10000*row[0],y=10000*row[1],t=10000*row[2],h=10000*row[3];
        Coeff a{},b{};ll p=x,q=y;
        for(int k=0;k<7;k++){
            ll w=row[4+k];
            a[k]=-w*w;b[k]=20000*w;
            p+=sign(2,k+1)*a[k];q+=sign(2,k+1)*b[k];
        }
        Cut c(x,y,t,0,a,b);
        // Add h times the unramified three-factor, with opposite
        // signs at the two dyadic levels of character 2.
        for(int l=0;l<4;l++){
            ll best=0;
            int e=l<2?1:-1,s=l%2?-1:1;
            for(int j:{3,-1,0})for(int u:{5,-1}){
                ll z=l<2?s*u*(2*j*p-(j?6:-3)*t):s*u*4*j*q;
                ll r=isqrt(8LL*1000000000000)+(z>0);
                assert(abs(z)<=8000000000000LL);
                ll v=divide_down(z*1000000,30*r)+divide_down(e*j*h,3);
                best=min(best,v);
            }
            c.ray[2][l]=best;
        }
        (row[4]?purity:lower).emplace_back(c);
    }
}
bool test(A v){
    A a{};
    for(int i=0;i<15;i++)a[i]=v[pkey[i]];
    ll l=950;
    for(auto& r:lower){
        ll f=r.lower(a);
        if(7*f>r.t+21)return false;
        if(r.t)l=max(l,(f-3)/10000);
    }
    assert(7*l<10000);
    for(auto& r:purity){
        ll f=max(energy(l)+(r.t*l+9999)/10000,S+(r.t+6)/7);
        if(r.lower(a)>f+3)return false;
    }
    return true;
}
bool stable(const Z& z){
    F c{},b{};c[0]=b[0]=64;
    for(int i=0;i<7;i++){
        c[mode[i]]=z[old[7+i]];
        b[mode[i]]=z[old[i]]*(i==6?1:2);
    }
    Mat u=eval(c),v=eval(b);
    Z4 y{};
    for(int i=0;i<4;i++){
        assert(val(u[i])==2);
        y=y+v[i]*u[i^3].strip()*u[i].strip().inv();
    }
    return y.div(256);
}
template<typename F> void visit(Lifts& r,int l,F& f){
    if(l<0){f(r.a);return;}
    if(l==13){
        for(int i=10;i<=13;i++){
            auto& w=r.rows[i];
            if(inner_product(r.a.begin()+i,r.a.end(),w.begin()+i,0)%D)return;
        }
        l=9;
    }
    auto& b=r.rows[l];int h=r.h[l],d=b[l];
    int t=inner_product(r.a.begin()+l+1,r.a.end(),b.begin()+l+1,0);
    if(t%d)return;
    int k=D/d;
    for(int a=-h+rem2(h-t/d,k);a<=h;a+=k){r.a[l]=a;visit(r,l-1,f);}
}
set<A> all[8],live[8];
void solve(int id,Basis W){
    if(id<1100||id>1160)return;
    spec120::Search s;s.go(id,W);
    for(auto v:s.records){
        if(v[11]||!v[8]||(!v[9]&&!v[13]))continue;
        int j=v[9]?3:7;
        if(v[6]==64&&(v[4]+v[5])%64)continue;
        bool hit=false;
        auto go=[&](const Z& z){
            if(z[j==3?X24:X120])return;
            if(z[V]==64&&z[Y8]){
                assert(!stable(z));return;
            }
            hit=true;
        };
        s.lifts.run(v);
        visit(s.lifts,16,go);
        if(!hit)continue;
        all[j].insert(v);
        if(test(v))live[j].insert(v);
    }
}
void run(){
    spec120::load();init();
    spec120::foreach(solve);
    assert(all[3].size()==35&&live[3].empty());
    set<A> expected{
      {-32,48,-24,-12,0,128,64,0,8,0,0,0,0,8,1},
      {-32,48,-24,-4,0,128,64,0,8,0,0,0,0,8,1},
      {-32,48,-24,4,0,64,64,0,8,0,0,0,0,8,1}
    };
    assert(all[7].size()==36&&live[7]==expected);
    for(int j:{3,7}){
        cout<<"pair 2,"<<j<<" "<<all[j].size()<<" -> "<<live[j].size()<<endl;
        for(auto v:live[j]){for(int x:v)cout<<x<<" ";cout<<endl;}
    }
}
}
#ifndef OCTMULTICROSS_INCLUDE
int main(){cross120::run();}
#endif
