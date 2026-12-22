// Nonzero Fourier coefficients at conductor 120. C++17, with assertions.
#define OCTMULTIFIVECASE_INCLUDE
#include "octmultifivecase.cc"
namespace normal120 {
using namespace fourunits;
using namespace four120;
struct Check:fiveunits::Trace {
    F odd(E7 a,int b,int p){return odd_value(a,b,p);}
    ll leaves=0,mod64=0,mod3=0,mod5=0,rest=0;
    int index;
    void periods(){
        for(int i=0;i<7;i++)for(int l:{3,5}){
            int p=l==3?27:25;
            F a=radical(powodd(E[i],step[L-1].q[i],p));
            assert(a[0]%l);
            for(int k=1;k<8;k++)assert(a[k]%(sf[eta[k]]%l?p:p/l)==0);
        }
    }
    bool possible(E7 a,int b,int l){
        // Write z=w or z=+/-sqrt(l) w, w a unit at l.
        const int p=l==3?27:25;
        F z=odd(a,b,p);
        if(tr(z)%l||(l==3&&(mask&1)&&tr(z)%9))return false;
        int d=l;while(d<p&&tr(z)%(d*l)==0)d*=l;
        int old=mask;mask&=~(l==3?1:2);
        F w=odd(a,b,p);
        mask=old;
        F inv=powodd(w,p*(l*l-1)-1,p);
        assert(mododd(prod(inv,w),p)==one);
        // g(z) h(w)/w agrees with z U_g U_h up to sign.
        for(int g=1;g<8;g++)for(int h=g;h<8;h++){
            F t=mododd(prod(mododd(prod(act(g,z),act(h,w)),p),inv),p);
            if(tr(t)%d)return false;
        }
        return true;
    }
    bool negative(E7 a,int b,int p){
        F z=odd(a,b,p);
        if(tr(z)%p)return true;
        for(int g=1;g<8;g++)if(mododd(z+act(g,z),p)==F{})return true;
        return false;
    }
    void finish(E7 a,int b){
        ++leaves;
        F w=mul(base_m(mask,64),power(generators[7],2*b,64),64);
        for(int k=0;k<7;k++)w=mul(w,power(E[k],a[k],64),64);
        F z=w;
        if(radical(z)[index]%64||tr(z)%64!=32)return;
        ++mod64;
        if(tr(odd(a,b,9))%9)return;
        if(!possible(a,b,3))return;
        ++mod3;
        if(!possible(a,b,5))return;
        if(!(mask&2)&&tr(odd(a,b,25))%25)return;
        ++mod5;
        for(int p:{11,13,19})if(!negative(a,b,p))return;
        cout<<"Witness "<<tag<<" "<<mask<<" "<<b;for(int i:a)cout<<" "<<i;cout<<endl;
        ++rest;
        assert(tag==2&&mask==6&&!b);
        assert(tr(odd(a,b,25))%25);
        const E7 short_form={0,1,-2,7,-3,-3,0};
        for(int i=0;i<7;i++){
            int h=a[i]-short_form[i];
            assert(h>=0);
            assert(normal(power(E[i],h,64),64)==one);
            assert(scalar_unit(powodd(E[i],h,17),17));
        }
    }
    static constexpr int radix[7]={3,12,3,12,3,6,3};
    std::vector<int8_t> table3=std::vector<int8_t>(139968);
    bool mod9(E7 a,int b){
        int k=b;
        for(int i=0;i<7;i++)k=k*radix[i]+a[i]%radix[i];
        assert(k<int(table3.size()));
        if(!table3[k])table3[k]=tr(odd(a,b,9))%9?-1:1;
        return table3[k]>0;
    }
    void lift(int j,E7 a,int b){
        if(j==3&&!mod9(a,b))return;
        if(j==6&&!(mask&2)&&tr(odd(a,b,5))%5)return;
        if(j==L){finish(a,b);return;}
        auto& S=step[j];
        F u=S.eval(S.base[b],a);
        for(int i=0;i<int(S.shifts.size());i++){
            const auto& v=S.scan[i];
            ll d=0;for(int h=0;h<8;h++)d+=ll(u[h])*v[h];
            if(d%S.p)continue;
            E7 y;for(int k=0;k<7;k++)y[k]=a[k]+S.shifts[i][k];
            lift(j+1,y,b);
        }
    }
    void run(int k,const set<pair<int,F>>& input){
        f=0;tag=eta[k];index=k;
        for(auto [m,v]:input){
           assert(!(radical(v)[k]%16));
           auto y=pack4(normal(mul(v,power(base_m(m,16),95,16),16),16));
           exponents.targets.insert(y);wanted.insert({m,y});
        }
        assert(wanted.size()==input.size()); // unique binary class
        exponents.run();frames();periods();
        for(int i=0;i<7;i++)for(int l:{3,5}){
            int p=l==3?9:5;
            int period=l==3?radix[i]:step[5].q[i];
            assert(step[l==3?2:5].q[i]%period==0);
            F a=radical(powodd(E[i],period,p));
            assert(a[0]%l);
            for(int k=1;k<8;k++)assert(a[k]%(sf[eta[k]]%l?p:p/l)==0);
        }
        for(int p:{11,13,17,19})for(int i=0;i<7;i++)
            assert(scalar_unit(powodd(E[i],step[L-1].q[i],p),p));
        int old=-1;
        set<uint32_t> used;
        for(auto [m,key]:wanted){
            F b{};for(int i=0;i<8;i++)b[i]=key>>(4*i)&15;
            F z=normal(mul(b,base_m(m,16),16),16);
            assert(input.count({m,z}));
            uint32_t canon=pack4(z);
            for(int g=1;g<8;g++){
                F w=normal(act(g,z),16);
                canon=min(canon,pack4(w));
            }
            if(!used.insert(canon).second)continue;
            if(m!=old){setup(m);old=m;fill(table3.begin(),table3.end(),0);}
            mask=m;
            for(auto [a,u]:exponents.by.at(key))lift(0,a,u);
        }
        cout<<"Binary label "<<tag<<" residues "<<wanted.size()<<" orbits "<<used.size()
            <<" lifts "<<leaves<<" "<<mod64<<" "<<mod3<<" "<<mod5<<" "<<rest<<endl;
        assert(rest==(tag==2?2:0));
    }
};
void proof(){
    prepare();six120::C.init();start();identities();
    auto O=basefour::orders(5,0);int keep=0;
    set<pair<int,F>> out[8];
    for(auto& B:O){
        Odd l(5,0,B);if(!l.ok(l.H))continue;
        ++keep;
        for(int k=1;k<8;k++){
            Eql a=l.H;
            l.eq(a,{},{},radical_form(k));
            for(auto v:l.Z)if(l.affine(a,v)){
                F z=normal(v,16);
                bool found=false;
                for(int m:C.coarse[pack3(z)]){
                    auto& u=C.masks[m];
                    if(u.sig!=0&&u.sig!=255)continue;
                    F w=normal(mul(z,u.inv,16),16);
                    if(!C.H.count(pack4(w)))continue;
                    assert(!found);found=true;
                    out[k].insert({m,z});
                }
                assert(found);
            }
        }
    }
    cout<<"Orders "<<O.size()<<" "<<keep<<endl;
    for(int k:{2,4,5,7,1,3,6})Check().run(k,out[k]);
}
}
#ifndef OCTMULTINORMAL_INCLUDE
int main(){normal120::proof();}
#endif
