// C++17 with assertions enabled. Signatures on the two four-element orbits.
#define OCTMULTIPAIR_INCLUDE
#include "octmultipair.cc"
namespace signpair120{
using namespace pairs120;
using Three=array<F,3>;
struct Choice{
    F projection;
    Three A,B;
    int label;
    bool contact;
    Three sum(int s=1)const{
        Three t{};
        for(int i=0;i<3;i++)t[i]=residue(s*(A[i]+B[i]),16);
        return t;
    }
};
int character(int s){
    for(int h=1;h<8;h++){
        int q=0;
        for(int g=0;g<8;g++)if(sign(h,g)<0)q|=1<<g;
        if(s==q||s==255-q)return h;
    }
    return 8;
}
F angle(const Basis& t,int j){
    F a{};
    for(int g=0;g<8;g++)if(sign(g,2^j)>0)a=a+sign(g,2)*t[g];
    return residue(a,16);
}
set<F> induction(Basis W,int j){
    Slice S(strip(kernel(W,255),2),2,true);
    set<F> T;
    auto c=half(power(rho,4,32));
    auto inv=power(c,95,16);
    assert(mul(c,inv,16)==one);
    S.each([&](F z){
        if(C.good(z,2,true)){
            z=residue(z,16);
            const auto& v=C.masks[286];
            auto f=pack4(normal(mul(z,v.inv,16),16));
            assert(C.H.count(f)&&C.H.at(f).size()==1);
            auto [a,b]=C.H.at(f).front();
            F r=mododd(prod(mododd(prod(v.a,a),3),powodd(rho,6,3)),3);
            F s=mododd(prod(mododd(prod(v.b,b),5),powodd(rho,30,5)),5);
            for(int k=0;k<8;k++){
                assert(mododd(act(k,r)-sign(k,4)*r,3)==F{});
                // The ramified factor -sqrt(5) contributes the sign of 4.
                assert(mododd(act(k,s)-sign(k,2)*s,5)==F{});
            }
            T.insert(mul(angle(Data(2,16).translates(z),j),inv,16));
        }
        return false;
    });
    return T;
}
vector<Choice> choices(Basis W,int j,int n){
    int h=j==3?6:7;
    auto L=kernel(W,j==3?60:150);
    for(int k=0;k<n;k++)cut(L);
    Slice S(L,n);
    vector<Choice> T;
    S.each([&](F z){
        z=residue(z,16);
        Basis a{};for(int g=0;g<8;g++){
            F t=half(prod(act(g,rho),invrho));
            a[g]=mul(residue(act(g,z),16),power(t,n,16),16);
        }
        Choice x{};
        x.projection=mul(angle(a,j),power(rho,n-6,16),16);
        auto inv=power(z,95,16);
        assert(mul(z,inv,16)==one);
        for(int i=1;i<=3;i++){
            x.A[i-1]=residue(sign(2,i)*mul(a[i],inv,16)-one,16);
            x.B[i-1]=residue(act(2,x.A[i-1]),16);
        }
        for(int m:C.coarse[pack3(z)]){
            auto& v=C.masks[m];bool ok=true;
            for(int g=0;g<8;g++)if(!(((v.sig>>g)^(v.sig>>(g^h)))&1))ok=false;
            if(!ok)continue;
            auto it=C.H.find(pack4(normal(mul(z,v.inv,16),16)));
            if(it==C.H.end())continue;
            x.label=character(v.sig);
            x.contact=false;
            if(!(m&1))for(auto& [u,b]:it->second){
                F t=mododd(prod(v.a,u),3);
                F r=mododd(prod(t,powodd(rho,3*n,3)),3);
                bool good=true;
                for(int g=0;g<8;g++)if(mododd(act(g,r)-sign(g,4)*r,3)!=F{})good=false;
                x.contact|=good;
            }
            T.push_back(x);
        }
        return false;
    });
    return T;
}
vector<F> matrices(){
    vector<F> T;
    for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)
    for(int c=-3;c<=3;c++)for(int e=-3;e<=3;e++){
        int d=-a-b-c,f=a+b-e;
        if(a*a+b*b+c*c+d*d>12||c*c+d*d+e*e+f*f>12)continue;
        if(abs(a+b)>2)continue;
        bool ok=true;
        for(int s:{-1,1})if((4+s*(a-b))*(4+s*(e-f))<(c-d)*(c-d))ok=false;
        if(ok)T.push_back({a,b,c,d,e,f});
    }
    return T;
}
bool accepts(const Choice& x,const Choice& y,const F& m){
    for(int k=0;k<3;k++){
        auto a=x.A[k],b=x.B[k],c=y.A[k],d=y.B[k];
        F t=k?8*root[2]:F{};
        if(residue(m[0]*a+m[1]*b+m[2]*c+m[3]*d-t,16)!=F{})return false;
        if(residue(m[2]*a+m[3]*b+m[4]*c+m[5]*d-t,16)!=F{})return false;
    }
    return true;
}
using State=array<int,4>;
set<State> evaluate(Basis W,int j){
    auto H=induction(W,j);
    auto A=choices(W,j,6),B=choices(W,j,10);
    auto R=matrices();
    map<Three,vector<Choice>> by;
    for(auto& y:B)by[y.sum(-1)].push_back(y);
    set<State> states;
    for(auto& a:A)for(auto& b:by[a.sum()]){
        State t={a.label,b.label,a.contact,b.contact};
        if(states.count(t))continue;
        bool hit=false;
        for(int u=1;u<16;u+=2)for(int v=1;v<16;v+=2)
            hit|=H.count(residue(u*a.projection+v*b.projection,16));
        if(!hit)continue;
        for(auto& m:R)if(accepts(a,b,m)){states.insert(t);break;}
    }
    return states;
}
void solve(int id,Basis W){
    if(id<1100||id>1160)return;
    for(int j:{3,7}){
        auto S=evaluate(W,j);
        set<State> target;
        if(j==3){
            target={{3,3,0,0},{5,5,0,0}};
            if(id==1120){target.insert({3,3,1,1});target.insert({4,4,0,0});}
        }else{
            target={{1,1,0,0},{1,4,0,1},{4,1,1,0},{4,4,1,1},
                    {2,2,0,0},{2,7,0,0},{7,2,0,0},{7,7,0,0}};
        }
        assert(S==target);
        cout<<id<<" j"<<j;
        for(auto x:S){cout<<" ";for(int b:x)cout<<b;}
        cout<<endl;
    }
}
}
#ifndef OCTMULTISIGNPAIR_INCLUDE
int main(){spec120::foreach(signpair120::solve);}
#endif
