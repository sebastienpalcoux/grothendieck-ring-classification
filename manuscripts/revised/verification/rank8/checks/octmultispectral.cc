// C++17. Keep assertions enabled and run next to octmultispectral.txt.
#include "verification.hpp"
#include <fstream>
#define OCTMULTITOP_INCLUDE
#include "octmultitop.cc"
namespace spec120 {
using namespace top120;
// Variable order: y12,y60,y40,y24,y120,x12,x60,x40,x24,x120, y8,v,x8,r, N12,N60,M5, M12,M60,N5, n1,...,n7,1
constexpr int Y12=0,Y60=1,Y40=2,Y24=3,Y120=4,X12=5,X60=6,X40=7,X24=8,X120=9,Y8=10,V=11,X8=12,R=13,N12=14,N60=15,M5=16,M12=17,M60=18,N5=19, NM=19,UNIT=27;
constexpr int K=28, D=8192;
using Z=Row<K>;
constexpr int old[15]={Y12,Y60,Y8,Y40,Y24,Y120,V,X12,X60,X8,X40,X24,X120,R,UNIT};
constexpr int mode[8]={1,5,2,6,3,7,4,0};
// Congruences for the five rows, all cleared modulo 8192.
struct All {
    Z z[5][8][8]{};
    Rows<K> rows;
    void push(Z a,int scale=1){for(auto& x:a)x=rem2(ll(x)*scale,D);rows.push_back(a);}
    void init(Basis W){
        for(auto a:local_rows(W)){
            Z r{};for(int i=0;i<=14;i++)r[old[i]]=a[i];
            push(r,8);
        }
        for(int i=0;i<7;i++){
            z[0][0][i][old[i+7]]=1;
            z[1][0][i][old[i]]=i<6?2:1;
            int h=mode[i];
            if(i<2){
               z[2][0][i][N12+i]=1;
               z[2][1][i][M12+i]=1;
               z[3][2][i][UNIT]=128;
               z[3][2][i][NM+h]=-16;
               z[4][4][i][UNIT]=128;
            }else if(i<6){
               for(int l:{1,3}){
                  int t=l==3&&i<4?-1:1;
                  z[3][l][i][UNIT]=128*t;
                  z[3][l][i][NM+h]=-16*t;
                  z[4][2*l][i][UNIT]=128*t;
               }
            }else {
               z[2][0][i][N5]=1;
               z[2][1][i][M5]=1;
               z[3][0][i][UNIT]=64;
               z[3][0][i][NM+h]=-8;
               z[4][0][i][UNIT]=64;
            }
        }
        for(int k=0;k<5;k++)z[k][0][7][UNIT]=64;
        Basis B[2];
        for(int r=0;r<8;r++){
            F a=at(r,0,D),b=act(4,at(r,1,D));
            B[0][r]=residue(prod(phi,a)+prod(one-phi,b),D);
            B[1][r]=residue(a+b,D);
        }
        for(int k=2;k<5;k++){
            int m=1<<k;
            for(int l=0;l<m/2;l++){
                for(auto c:top120::rows){
                    Z r{};
                    for(int i=0;i<8;i++)for(int j=0;j<K;j++)r[j]+=c[i]*z[k][l][i][j];
                    push(r,D/16);
                }
                for(auto x:W)for(int f=0;f<2;f++){
                    Z r{};F a=residue(x,D);
                    for(int j=k;j>=0;j--){
                        int d=1<<max(j-1,0);
                        int mult=(j==k||(j>0&&(l&d))?1:-1)*d;
                        for(int i=0;i<8;i++){
                            int t=rem2(tr(mulp(B[f][i],a,D)),D);
                            for(int u=0;u<K;u++)r[u]+=mult*t*z[j][l%d][i][u];
                        }
                        a=residue(act(5,mulp(a,a,D)),D);
                    }
                    push(r,16/m);
                }
            }
        }
    }
    Rows<K> H;
    explicit All(Basis W){init(W);H=echelon(rows,D);}
};
void foreach(void (*run)(int,Basis)){
    prepare();setup();C.init();
    auto O=orders(2);
    map<Basis,vector<Basis>> S;
    for(auto& A:O)S[orbit_order(A)].push_back(A);
    assert(O.size()==1781&&S.size()==1433);
    for(int id:ids){
        auto& [W,V]=*next(S.begin(),id-1);
        assert(V.size()==1&&V[0]==W);
        run(id,W);
    }
}

constexpr int key[15]={Y8,X8,R,V,N5,M60,M12,20,21,22,23,24,25,26,27};
// original y,v,x,r,M12,M60,N5,n1-n7,1
constexpr int pkey[15]={0,2,3,1,6,5,4,7,8,9,10,11,12,13,14};
using A=Row<15>;
constexpr ll DEN=48*256;
// Linear support function on the 15 coordinates indexed by key.
struct Form {
    array<ll,15> c{};
    ll t;
    ll value(const A& a,int k=0)const{
        return inner_product(a.begin()+k,a.end(),c.begin()+k,0ll);
    }
    ll lower(const A& a)const{
        return divide_down(value(a),DEN)-1;
    }
    explicit Form(const Cut& f):t(f.t){
        c[14]=6*256*f.base;
        for(int i=0;i<6;i++){
            auto [p,r,u,v]=f.ray[i];
            if(i!=2)assert(p==r&&u==v);
            else {c[0]=12*(u-v);c[1]=12*(p-r);}
            ll x=3*(p+r),y=3*(u+v);
            int h=6+mode[i];
            if(i<2){
                c[14]+=128*(x+y);c[h]-=8*(x+y);
                c[6-i]+=x-y;
            }else{
                c[14]+=256*x;c[h]+=16*(y-x);
            }
        }
        auto [p,r,u,v]=f.ray[6];assert(u==v);
        ll g=2*p+4*r+6*u;
        c[14]+=64*g;c[4]+=g;c[3]+=2*g-24*u;
        c[10]-=4*g;c[2]+=16*(p-r);
    }
};
vector<Form> lin,pure;
vector<Form> mix[21];
void load(){
    ifstream f("octmultispectral.txt");assert(f);
    char k;ll x,y,t;
    while(f>>k>>x>>y>>t){
        assert(abs(x)<=1100000&&abs(y)<=1100000&&t>=0&&t<=1100000);
        x*=10000;y*=10000;t*=10000;
        Coeff a{},b{};
        if(k=='L'){
            assert(t==0||t==S);
            lin.emplace_back(Cut(x,y,t,0));
        }else if(k=='P'){
            for(int i=0;i<7;i++){
                ll r;assert(f>>r);assert(abs(r)<=50000);
                a[i]=-r*r;b[i]=20000*r;
            }
            pure.emplace_back(Cut(x,y,t,0,a,b));
        }else{
            assert(k=='M');
            for(int i=0;i<7;i++)for(int j=0;j<3;j++){
                a={};b={};if(!j)a[i]=S;else b[i]=j==1?S:-S;
                mix[3*i+j].emplace_back(Cut(x,y,0,t,a,b));
            }
        }
    }
    assert(f.eof()&&!lin.empty()&&!pure.empty()&&!mix[0].empty());
}
ll energy(ll l){
    assert(l>=950&&l*7<10000);
    return 7*S-300000*l-12LL*isqrt(l*(10000-6*l)*S);
}
// Restore the thirteen remaining variables by triangular back substitution.
struct Lifts {
    Rows<K> rows;
    Z a{};
    int h[20]{};
    ll total=0,groups=0;
    int n(int i)const{return a[NM+i];}
    void visit(int i){
        if(i<0){++total;return;}
        if(i==13){
            for(int t=10;t<=13;t++){
                auto& w=rows[t];
                if(inner_product(a.begin()+t,a.end(),w.begin()+t,0)%D)return;
            }
            i=9;
        }
        auto& r=rows[i];
        int d=r[i],t=inner_product(a.begin()+i+1,a.end(),r.begin()+i+1,0);
        if(t%d)return;
        int k=D/d;
        for(int j=-h[i]+rem2(h[i]-t/d,k);j<=h[i];j+=k){
            a[i]=j;visit(i-1);
        }
    }
    void run(A v){
        for(int j=0;j<7;j++)a[NM+1+j]=v[7+j];
        a[UNIT]=1;
        for(int j=0;j<4;j++)a[10+j]=v[j];
        for(int j=0;j<3;j++)a[17+j]=v[4+j];
        h[N12]=8*n(1);h[N60]=8*n(5);h[M5]=4*n(4);
        for(int j=0;j<6;j++)if(j!=2){
            int x=old[7+j],y=old[j];
            if(j<2){
                assert(a[M12+j]%4==0);
                h[x]=32-2*n(mode[j])+a[M12+j]/4;
                h[y]=32-2*n(mode[j])-a[M12+j]/4;
            }else{
                h[x]=64-4*n(mode[j]);h[y]=4*n(mode[j]);
            }
        }
        ll before=total;
        visit(16);
        if(total>before)++groups;
    }
};

struct Search {
    Rows<15> H;
    Lifts lifts;
    A a{};
    int id;
    ll linear=0,spectral=0;
    vector<A> records;
    void init(Basis W){
        All M(W);lifts.rows=M.H;
        M.rows.clear();
        for(auto x:M.H){
            Z r{};
            int t=0;for(int i=0;i<28;i++)if(find(key,key+15,i)==key+15)r[t++]=x[i];
            assert(t==13);for(int i=0;i<15;i++)r[13+i]=x[key[i]];
            M.rows.push_back(r);
        }
        auto L=echelon(M.rows,D);
        for(int i=13;i<28;i++){
            A v{};for(int j=i;j<28;j++)v[j-13]=L[i][j];H.push_back(v);
        }
    }
    int n(int i)const{return a[6+i];}
    // Return true if the mixed-sign case is excluded.
    bool mixed()const{
        ll sum=0;
        for(int i=0;i<7;i++){
            ll b[3]={S/196,-100*S,-100*S};
            for(int j=0;j<3;j++)for(auto& r:mix[3*i+j])b[j]=max(b[j],r.lower(a));
            if(b[1]+b[2]>0)return true;
            ll u=-min(b[1],b[2]);
            assert(u<2*S);
            sum+=(u*u+b[0]-1)/b[0];
        }
        return sum<39*S/10;
    }
    void run(){
        ll z=0;
        for(auto& r:lin){
            ll v=r.lower(a);
            if(v*7>r.t+7)return;
            if(r.t)z=max(z,v);
        }
        ++linear;
        ll l=z/10000-1;
        assert(l>=950&&7*l<10000);
        assert(mixed());
        bool reject=true;
        ll left=l;
        // The final endpoint stands for 1/7.
        for(ll right:{1000,1050,1100,1150,1200,1250,1300,1350,1400,1430}){
            if(right<=left)continue;
            ll g=energy(left),h=right==1430?S:energy(right);
            bool cut=false;
            for(auto& r:pure){
              ll f=max(g+(r.t*left+9999)/10000,h+(right==1430?(r.t+6)/7:(r.t*right+9999)/10000));
              if(r.lower(a)>f+3){cut=true;break;}
            }
            if(!cut){reject=false;break;}
            left=right;
        }
        if(reject)return;
        ++spectral;
        A u;for(int i=0;i<15;i++)u[pkey[i]]=a[i];
        auto before=lifts.total;
        lifts.run(u);
        if(lifts.total!=before)records.push_back(u);
    }
    // Lower bounds over the entire box of unassigned coordinates.
    bool possible(int i)const{
        for(auto& r:lin){
            auto& c=r.c;ll v=8*r.value(a,i+1);
            v-=8*abs(c[0])*4*n(2);
            if(i>=1)v-=8*abs(c[1])*(64-4*n(2));
            if(i>=2){
               ll p=min(2*c[2],-c[2]);
               if(i==2)v+=p*(64+a[4]+2*a[3]-4*n(4));
               else {
                   ll w=min(p+2*c[3],-2*c[3]);
                   if(i==3)v+=2*w*(64+a[4]-4*n(4));
                   else v+=4*min(w+2*c[4],-2*c[4])*(64-4*n(4));
               }
            }
            if(i>=5)v-=8*abs(c[5])*(128-8*n(5));
            if(i>=6)v-=8*abs(c[6])*(128-8*n(1));
            if(v*7>8*DEN*(r.t+21))return false;
        }
        return true;
    }
    void rec(int i){
        if(i<0){run();return;}
        if(i!=0&&!possible(i))return;
        int h=n(2),l=0,u=0;
        switch(i){
            case 6: u=128-8*n(1);l=-u;break;
            case 5: u=128-8*n(5);l=-u;break;
            case 4: u=64-4*n(4);l=-u;break;
            case 3: u=(64+a[4]-4*n(4))/2;l=-u;break;
            case 2: u=min(63,(64+a[4]+2*a[3]-4*n(4))/4);l=-(64+a[4]+2*a[3]-4*n(4))/8;break;
            case 1: u=64-4*h;l=-u;break;
            case 0: u=4*h;l=-u;break;
        }
        auto& b=H[i];int d=b[i];
        int t=inner_product(a.begin()+i+1,a.end(),b.begin()+i+1,0);
        if(t%d)return;
        int k=D/d;
        for(int r=l+rem2(-t/d-l,k);r<=u;r+=k){a[i]=r;rec(i-1);}
    }
    void go(int i,Basis W){
        id=i;init(W);
        auto U=images(W);
        int masks=0;
        Slice B(strip(kernel(W,255),2),2,true),tail=B;
        tail.shrink();
        F h;h.fill(256);
        auto coefficient=[](F a){return radical(mulp(a,prod(rho,rho),256));};
        for(auto a:tail.R){
            auto y=coefficient(a);for(int i=1;i<8;i++)h[i]=gcd(h[i],y[i]);
        }
        B.each([&](F z){
           if(C.good(z,2,true)){
              if(id==1120||id==1145||id==1147||id==1149||id==1151){
                  F b=residue(z,16),a=Data(2,16).translates(b)[1];
                  F u=residue(mul(a,power(b,95,16),16)-one,8);
                  assert(residue(u,4)==F{} && u[2]==4 && u[6]==0);
              }
              F t=coefficient(z);
              for(int i=1;i<8;i++)if(!(t[i]%h[i]))masks|=1<<eta[i];
           }
           return false;
        });
        auto recn=[&](auto&& self,int i,int w)->void{
            if(w>173*16)return;
            if(i==6){
                F n{};int E=0;
                for(int j=1;j<8;j++){
                   n[j]=a[6+j];if(n[j])E|=1<<j;
                   if(n[j]==16&&!(masks>>j&1))return;
                }
                if(E&&!diag[E].test(U,n))return;
                rec(6);return;
            }
            auto& b=H[i];int d=b[i];
            int t=inner_product(a.begin()+i+1,a.end(),b.begin()+i+1,0);
            if(t%d)return;
            int k=D/d;
            constexpr int cost[]={0,288,0,0,447,129,0,0};
            for(int r=rem2(-t/d,k);r<=16;r+=k){a[i]=r;self(self,i-1,w+r*cost[i-6]);}
        };
        a[14]=1;
        if(H[14][14]==D)recn(recn,13,0);
        static const map<int,array<ll,4>> target={
            {225,{}},{241,{128,3,0,0}},
            {1120,{8586,713,593,1734300}},
            {1145,{3541,349,293,528816}},
            {1147,{3541,349,292,487976}},
            {1149,{3712,496,284,345328}},
            {1151,{3712,496,284,347436}},
            {1195,{17548,1256,0,0}},{1197,{17548,1256,0,0}}
        };
        array<ll,4> result={linear,spectral,lifts.groups,lifts.total};
        assert(result==target.at(id));
        cout<<id;for(ll t:result)cout<<" "<<t;cout<<endl;
        for(auto u:records){
            assert(u[7]==0&&u[10]==0&&(u[6]==48||u[6]==64));
            assert(u[9]>0||u[8]>0);
            if(u[11]){ // positive primitive mass at conductor sixty
                assert(u[6]==64 && (u[8]+u[12])%2==0);
                assert(u[11]==4 || (u[11]==8 && (u[4]+u[5])%64));
            }else{
                auto pair=[&](int h,int k){
                    for(int j=1;j<8;j++)if(u[6+j]!=8*(j==h||j==k))return false;
                    return true;
                };
                assert(pair(2,3)||pair(2,6)||pair(2,7)||pair(3,7));
            }
        }
    }
};
void run(int id,Basis W){ Search R;R.go(id,W); }
}
#ifndef OCTMULTISPECTRAL_INCLUDE
int main(){ spec120::load();spec120::foreach(spec120::run); }
#endif
