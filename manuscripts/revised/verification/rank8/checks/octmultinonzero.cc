// Nonzero Fourier coefficients at conductor 120. C++17, with assertions.
#define OCTMULTIFOUR_INCLUDE
#include "octmultifour.cc"
namespace nonzero120 {
using namespace fourunits;
using namespace four120;
struct Check:Sieve {
    ll leaves=0,mod64=0,mod3=0,rest=0;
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
    void witness(E7 a,int b){
        // The two remaining lifts for the binary label 3.
        assert(tag==3&&mask==31&&!b);
        assert((a==E7{0,3,0,80635,0,1,80639})||
               (a==E7{40320,3,0,80635,0,40321,40319}));
        const E7 short_form={0,3,0,-5,0,1,-1};
        for(int i=0;i<7;i++){
            int h=a[i]-short_form[i];
            assert(h>=0);
            assert(normal(power(E[i],h,64),64)==one);
            assert(scalar_unit(powodd(E[i],h,7),7));
            F v=radical(powodd(E[i],h,25));
            assert(v[0]%5);
            for(int k=1;k<8;k++)assert(v[k]%(sf[eta[k]]%5?25:5)==0);
        }
        assert(tr(odd(a,b,25))%25!=0);
    }
    bool stronger()const{return tag==3||tag==4||tag==5;}
    void finish(E7 a,int b){
        ++leaves;
        F w=mul(base_m(mask,64),power(generators[7],2*b,64),64);
        for(int k=0;k<7;k++)w=mul(w,power(E[k],a[k],64),64);
        F z=mul(w,prod(rho,rho),64);
        if(radical(z)[index]%64||tr(z)%64!=32)return;
        ++mod64;
        if(stronger()&&tr(odd(a,b,9))%9)return;
        if(!possible(a,b,3))return;
        ++mod3;
        if(!possible(a,b,5))return;
        if(stronger())witness(a,b);
        else if(!negative(a,b,13)||!negative(a,b,19))return;
        ++rest;
    }
    void lift(int j,E7 a,int b){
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
    void run(int k,const set<F>& input){
        f=0;tag=eta[k];index=k;
        for(F v:input)add(v);
        assert(wanted.size()==input.size()); // unique binary class
        exponents.run();frames();periods();
        int old=-1;
        set<uint32_t> used;
        for(auto [m,key]:wanted){
            F b{};for(int i=0;i<8;i++)b[i]=key>>(4*i)&15;
            F z=normal(mul(b,base_m(m,16),16),16);
            assert(input.count(z));
            uint32_t canon=pack4(z);
            for(int g=1;g<8;g++){
                F s=half(prod(act(g,rho),invrho));
                F w=normal(mul(act(g,z),prod(s,s),16),16);
                canon=min(canon,pack4(w));
            }
            if(!used.insert(canon).second)continue;
            if(m!=old){for(auto& s:step)s.setup(m);old=m;}
            mask=m;
            for(auto [a,u]:exponents.by.at(key))lift(0,a,u);
        }
        cout<<"Binary label "<<tag<<" residues "<<wanted.size()
            <<" orbits "<<used.size()<<" lifts "<<leaves<<" "<<mod64<<" "<<mod3<<" "<<rest<<endl;
        assert(rest==(tag==3?2:0));
    }
};
void proof(){
    prepare();six120::C.init();start();identities();
    auto O=basefour::orders(5,2);int keep=0;
    set<F> out[8];
    for(auto& B:O){
        Odd l(5,2,B);if(!l.ok(l.H))continue;
        ++keep;
        for(int k:{2,4,5,7,1,3,6}){
            Eql a=l.H;
            l.eq(a,{},{},radical_form(k));
            for(auto v:l.Z)if(l.affine(a,v))out[k].insert(normal(v,16));
        }
    }
    cout<<"Orders "<<O.size()<<" "<<keep<<endl;
    for(int k:{2,4,5,7,1,3,6})Check().run(k,out[k]);
}
}
#ifndef OCTMULTINONZERO_INCLUDE
int main(){nonzero120::proof();}
#endif
