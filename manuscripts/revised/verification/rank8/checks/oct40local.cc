// Local cubic moments at conductor forty. Run in the same directory as
// oct40lower.hpp and octforty.hpp, with C++17 and assertions enabled.
#include "oct40lower.hpp"

namespace Cubic {
constexpr int q=16,mod=4096;
using Z=Row<7>;
// Coordinates at 5,8,40r,20 (two),40c (two).
constexpr Z digits[2][4]={
    {{4},{0,1,1,0,0,2},{0,0,0,4},{0,-1,-1,0,0,2}},
    {{-4},{0,1,-1,0,0,0,2},{0,0,0,0,4},{0,-1,1,0,0,0,2}}
};
int ordinal(int k){return k<3?k:k<5?3:4;}
int inner(Z a,Z b){return inner_product(a.begin(),a.end(),b.begin(),0);}
fr raw(Z a){
    fr d{};
    for(int h=0;h<8;h++){
        root z{};
        for(int i=0;i<4;i++){
            int s=inner(a,digits[h%2][i]);
            assert(s%8==0);
            z[i]=s/8;
        }
        d[h]=odd(z,(h&2?-1:1)*(h&4?5:1));
    }
    return d;
}
int v(int x){return x?4*ord2(abs(x)):100;}
int valuation(root z){
    auto [a,b,c,d]=z;
    return min({v(a+b+c+d),1+v(b+2*c+3*d),2+v(c+3*d),3+v(d)});
}
root divide(root u){
    auto [a,b,c,d]=u;
    int s=a-b-c-d;
    assert(!(s%2));s/=2;
    return {s,s+b,s+b+c,s+b+c+d};
}
using Charge=Row<119>;
Charge moments(fr r,int n){
    fr t[2];
    for(int h=0;h<2;h++){
        fr a=r;
        for(int i=valuation(a[h]);i>0;i--)for(auto& w:a)w=divide(w);
        root u=inv(a[h]);
        for(int j=1;j<8;j++)t[h][j]=a[plusG(j,h)]*u-zi;
    }
    Charge out{};int k=0;
    auto rec=[&](auto&& self,int l,int d,root a,root b)->void{
        if(d){
            int m=(a[0]+b[0])*n;
            assert(!(m%2));
            out[k++]=rem2(m/2,mod);
        }
        if(d<3)for(int j=l;j<8;j++)
           self(self,j,d+1,a*t[0][j],b*t[1][j]);
    };
    rec(rec,1,0,r[0]*r[0],r[1]*r[1]);
    assert(k==119);
    return out;
}

struct Linear {
    Rows<7> L;
    explicit Linear(Basis A){
        Rows<7> R;
        for(auto& d:digits)for(auto a:d)R.push_back(q*a);
        for(F b:A)for(int g=0;g<8;g++){
            F a=act(g,b);
            array<Z,4> h{};
            auto term=[&](int c,int m){
                for(int l=0;l<2;l++){
                    int i=rem2(3*m,8),r=(((l?4:2)*m)%5+5)%5;
                    Z v=(i>=4?-c:c)*digits[l][i%4];
                    if(r)h[r-1]=h[r-1]+v;
                    else for(auto& z:h)z=z+(-1)*v;
                }
            };
            term(a[0],0);
            for(int i=1;i<8;i++){
                term(a[i],indexK[i]);term(a[i],-indexK[i]);
            }
            for(auto z:h)R.push_back(z);
        }
        L=echelon(R,8*q);
    }
    Rows<119> charges(){
        Rows<119> R;
        constexpr K cap={2048,4096,4096,4096,2048};
        for(int mask=1;mask<32;mask++){
            // Minimum orbit modulo common sign on the given support.
            int count=0;
            for(int g=0;g<8;g++)for(int t:{1,-1}){
                bool ok=true;
                for(int i=0;i<5;i++)if(mask>>i&1)
                    if(weight(i+1,g)!=t*(i<3?1:2))ok=false;
                if(ok)count++;
            }
            assert(count&&8%count==0);
            int n=8/count;
            Z a{},b{};
            for(int i=0;i<7;i++){
                int j=ordinal(i);
                if(mask>>j&1)b[i]=isqrt(cap[j]/n);
            }
            auto rec=[&](auto&& self,int i)->void{
                if(i<0){
                    K costs{};
                    for(int k=0;k<7;k++)costs[ordinal(k)]+=n*a[k]*a[k];
                    for(int k=0;k<5;k++)
                        if(costs[k]>cap[k]||!!costs[k]!=(mask>>k&1))return;
                    auto r=raw(a);
                    int k=valuation(r[0]);
                    if(k>=6&&k==valuation(r[1]))R.push_back(moments(r,n));
                    return;
                }
                a[i]=0;int u=L[i][i],s=inner(L[i],a);
                if(s%u)return;
                int step=8*q/u;
                for(int w=-b[i]+rem2(b[i]-s/u,step);w<=b[i];w+=step){
                    a[i]=w;self(self,i-1);
                }
            };
            rec(rec,6);
        }
        return R;
    }
};

bool nonconstant(Basis A){
    Lattice L(q);L.a=A;
    bool possible=false;
    auto check=[&](F x){
        for(int h=1;h<8;h++)if(!L.contains(act(h,x)))return;
        auto r=masks.at(proj(x,4));
        assert(r.size()==1);
        possible|=*r.begin()!=0;
    };
    auto visit=[&](auto&& self,int i,F x)->void{
        if(i==8){check(x);return;}
        for(int a=0;a<q/A[i][i];a++)self(self,i+1,residue(x+a*A[i],q));
    };
    // Normalize the odd constant coordinate to one.
    for(int i=1;i<8;i++)for(int a:A[i])assert(!(a%2));
    visit(visit,1,one);
    return possible;
}
bool in(Charge v,const Rows<119>& H){
    for(int i=0;i<119;i++){
        int a=H[i][i];if(v[i]%a)return false;
        int b=v[i]/a;
        for(int j=i;j<119;j++)v[j]=rem2(v[j]-b*H[i][j],mod);
    }
    return true;
}
void run(){
    prepare();masks=classes0(4);
    int u=-1;
    for(Basis A:orders(2,4)){
        u++;
        if(!set<int>{60,105,144,228,229,243,255}.count(u))continue;
        if(nonconstant(A)){
            assert(u==105||u==229);
            Lattice L(q);L.a=A;
            for(auto z:A)for(int g=1;g<8;g++)assert(L.contains(act(g,z)));
            cout<<"order "<<u<<" allows a nonconstant sign"<<endl;
            continue;
        }
        assert(u!=105&&u!=229);
        Linear d(A);
        auto r=d.charges();
        int tested=0,bad=0;
        auto L=echelon(r,mod);
        for(int x:{-8,8})for(int y:{-16,0,16})for(int z:{-8,8}){
            if(x==8&&y)continue;
            K c={-4,x,y,z,0};
            auto w=row(c,q);
            if(in(moments(w,8),L))bad++;
            tested++;
        }
        assert(bad==0);
        cout<<"order "<<u<<" rows "<<r.size()<<" tests "<<tested<<" survivors "<<bad<<endl;
    }
}
}
#ifndef OCT40LOCAL
int main(){Cubic::run();}
#endif

