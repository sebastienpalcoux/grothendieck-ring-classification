// C++17, keep assertions enabled, run next to octmultispectral.txt.
#define OCTMULTICROSS_INCLUDE
#include "octmulticross.cc"
namespace parity120 {
using namespace cross120;
constexpr ll coeffs[][12]={
{10000,0,0,5052,10000},
{10000,10000,0,7251,10000},
{10000,0,0,5915,10000},
{10000,0,0,10000,10000},
{30000,0,10000,15000,15000},
{30000,0,10000,10821,15000},
{30000,0,10000,6294,15000},
{164978,63497,80341,37559,91851,4642,12822,6667,8412,7988,21649,11374},
};
vector<Form> lo,hi;
void initbounds(){
    for(auto& r:coeffs){
        ll x=r[0]*10000,y=r[1]*10000,t=r[2]*10000;
        ll u=r[3]*10000,v=r[4]*10000;
        Coeff a{},b{};
        for(int k=0;k<7;k++){a[k]=-r[k+5]*r[k+5];b[k]=20000*r[k+5];}
        Cut h(x,y,t,0,a,b);
        // The extra term in the unscaled expression is
        // (-u p_hat_8-v p_hat_24-sqrt((2u^2+v^2)/96))/8.
        h.base-=1+isqrt((2*u*u+v*v)/96);
        for(int k:{2,4}){
            ll p=x-(k==2?u:v),q=y;
            for(int i=0;i<7;i++){
                p+=a[i]*sign(i+1,label[k]);
                q+=b[i]*sign(i+1,label[k]);
            }
            for(int l=0;l<4;l++)h.ray[k][l]=minimum_ray(conductor[k],l,p,q,t);
        }
        (r[5]?hi:lo).emplace_back(h);
    }
}
bool survives(A v){
    A a{};for(int i=0;i<15;i++)a[i]=v[pkey[i]];
    ll l=950;
    for(auto& r:lo){
        ll f=r.lower(a);
        if(7*f>r.t+21)return false;
        if(r.t)l=max(l,(f-3)/10000);
    }
    assert(7*l<10000);
    for(auto& r:hi){
        ll f=max(energy(l)+(r.t*l+9999)/10000,S+(r.t+6)/7);
        if(r.lower(a)>f+3)return false;
    }
    return true;
}
F cv(Z4 z){
    U c[]={z.a,z.b,z.c,z.d};
    F b{};
    for(int i=0;i<4;i++)b=b+int(c[i]%16)*power(residue(zeta8,16),i,16);
    return residue(b,16);
}
void check(int id,Basis W){
    if(id!=1120)return;
    Slice B(strip(kernel(W,255),2),2,true);
    set<F> units;
    B.each([&](F z){
        if(C.good(z,2,true))units.insert(residue(z,16));
        return false;
    });
    spec120::Search s;s.go(id,W);
    set<F> rows;
    for(auto v:s.records)if(v[8]==8&&v[9]==8&&!v[11]&&!v[13]){
        if(v[6]!=64||v[4]!=128||v[5]!=64)continue;
        auto collect=[&](const Z& x){
            if(x[X24]!=0)return;
            F z{};z[0]=64;
            for(int k=0;k<7;k++)z[mode[k]]=x[old[7+k]];
            rows.insert(z);
        };
        s.lifts.run(v);cross120::visit(s.lifts,16,collect);
    }
    cout<<"order 1120, projective residues "<<units.size()<<", C rows "<<rows.size()<<endl;
    for(auto y:rows){
        auto a=eval(y)[0];
        assert(val(a)==2);
        F u=mul(power(cv(a.strip()),95,16),half(mul(prod(rho,rho),residue(one-im,32),32)),16);
        for(auto z:units){
            F w=mul(z,u,16),r{};
            for(int h=0;h<4;h++)r=r+(4-3*sign(h,1))*act(h,w);
            assert(residue(r,16)!=F{});
        }
    }
}
void run(){
    cross120::run();
    initbounds();
    int k=0;
    for(auto v:all[3]){
        if(survives(v)){
            k++;
            for(int i=0;i<7;i++)cout<<v[i]<<" ";cout<<endl;
            assert((v[1]==48&&v[3]==-28&&v[6]==64)
                 ||(v[4]==128&&v[5]==64&&v[6]==64));
        }
    }
    cout<<"angular "<<all[3].size()<<" -> "<<k<<endl;
    spec120::foreach(check);
}
}
#ifndef OCTMULTIPARITY_INCLUDE
int main(){parity120::run();}
#endif
