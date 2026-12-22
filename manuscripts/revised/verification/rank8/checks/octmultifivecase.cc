// q=16 and j=0. Run in the directory with the three data files.
// C++17. Assertions must be enabled.
#define OCTMULTIFOUR_INCLUDE
#include "octmultifour.cc"

namespace four120 {
struct Refined {
    using Tag=pair<int,Profile>;
    set<Tag> done;
    // Tag 8 fixes the mode of conductor eight at three.
    // Tag 340 restricts the normalized coefficient at forty.
    ll bound(Tag key,ll x,ll y,ll t,Coeff A={},Coeff B={})const{
        auto& p=key.second;
        Cut c(x,y,t,0,A,B);
        if(key.first!=0){
            bool eight=key.first==8;
            int k=eight?2:3;
            ll u=x,v=y;
            for(int i=0;i<7;i++){
               u+=A[i]*sign(i+1,label[k]);
               v+=B[i]*sign(i+1,label[k]);
            }
            ll rt=isqrt(ll(conductor[k])*1000000000000LL);
            auto norm=[&](ll z){assert(z<=0);return divide_down(1000000*z,rt);};
            auto& r=c.ray[k];
            if(eight){
               auto c=[&](ll v){return norm(min(v,divide_down(-v,5)));};
               r[0]=c(u-t);r[1]=c(-u+t);r[2]=c(2*v);r[3]=c(-2*v);
            }else{
               assert(key.first==340&&p[7]==256&&p[8]==0);
               r[0]=r[1]=norm(divide_down(-max({abs(-u+3*t),abs(2*u+3*t),abs(2*u)}),3));
            }
        }
        ll f=6*256*c.base;
        for(int i=0;i<6;i++){
            auto [b,d,u,v]=c.ray[i];
            int X=i==2?p[15]:0,Y=i==2?p[13]:0;
            assert(i==2||(b==d&&u==v));
            int a=p[1+2*i],g=p[2+2*i];
            f+=3*((a+X)*b+(a-X)*d+(g+Y)*u+(g-Y)*v);
        }
        auto r=c.ray[6];
        f+=2*(p[0]+2*p[16])*r[0]+4*(p[0]-p[16])*r[1]+6*(p[0]-p[14])*r[2];
        return divide_down(f,48*256)-1;
    }
    void load(const char* name){
        ifstream f(name);assert(f);
        int flag;int count=0;
        while(f>>flag){
            Tag key;key.first=flag;
            for(int& v:key.second){assert(f>>v);assert(abs(v)<=256);}
            ll x,y,t;int n;
            assert(f>>x>>y>>n);
            assert(abs(x)<=5000000&&abs(y)<=5000000);
            ll lower=bound(key,1000*x,1000*y,S);
            if(!n)assert(7*lower>S+7);
            else{
                assert(n==1);
                ll l=lower/1000-1;
                assert(l>=9400&&l*7<100000);
                int end;
                assert(f>>end>>x>>y>>t);
                assert(end==14286&&max({abs(x),abs(y),abs(t)})<=5000000);
                Coeff A{},B{};
                for(int i=0;i<7;i++){
                    ll r;assert(f>>r);assert(abs(r)<=300000);
                    A[i]=-((r*r+99)/100); B[i]=2000*r;
                }
                ll b=7*S-30000*l-12*isqrt(l*(100000-6*l)*1000000LL);
                ll u=max(b+(1000*t*l+99999)/100000,S+(1000*t+6)/7);
                assert(bound(key,1000*x,1000*y,1000*t,A,B)>u+3);
            }
            done.insert(key);
            count++;
        }
        assert(f.eof()&&count>0);
    }
    bool excludes(const Spec& a,int tag=0)const{return done.count({tag,profile(a)});}
};
}

namespace fivecase{
using namespace four120;
using four120::Class;
using four120::Profile;
using six120::C;
using anti120::powodd;
using anti120::mododd;
struct Filter{
    Refined planes;
    Planes original;
    Vac V;
    set<Class> single;
    ll n[10]{};
    set<Profile> profiles;
    set<Basis> orders;
    Filter():V(16,Basis{},Gram(16,Basis{},Rows<15>{}),3){
        planes.load("octmultifivecase.txt");
        original.load("octmultifour.txt");
    }
    // Cubing modulo three removes the nilpotent part.
    bool check0(Class y){
        auto& [m,z]=y;assert(!m);
        auto key=six120::pack4(global120::normal(z,16));
        assert(C.H.at(key).size()==1);
        return radical(C.H.at(key).front().first)[4]%3;
    }
    vector<Class> pass(Odd& L,const Spec& a){
        n[0]++;
        if(original.excludes(a))return {};
        n[1]++;
        Eql A=L.H;L.add(A,a);
        Stable H(a,0,V);Space S(4,H);
        assert(S.lambda()&&S.gamma());
        S.beta(A);assert(L.ok(A));
        auto z=classes(A,L);sort(z.begin(),z.end());
        z.erase(unique(z.begin(),z.end()),z.end());
        vector<Class> valid;
        bool eight=false,five=false;
        for(auto y:z){
            auto& [m,w]=y;
            int r=group3(y,0);
            if(!(r&240)&&original.excludes(a,5))continue;
            five=true;
            if(!(r&204)&&planes.excludes(a,8))continue;
            eight=true;
            if(a[off+A12+4]){valid.push_back(y);continue;}
            if(!m){assert(check0(y));continue;}
            if(m==6){
                assert(r==51&&a[off+A12+6]==D&&planes.excludes(a,340));
            }else{
                assert(m==109);
                const Profile p={256,256,0,128,128,0,256,256,0,256,0,256,0,-256,256,0,32};
                assert(profile(a)==p);
            }
            single.insert(y);
        }
        n[2]+=five;
        n[3]+=eight;
        if(!valid.empty()){
            n[4]++;
            profiles.insert(profile(a));
            auto p=profile(a);
            n[5]+=p[6]==128&&p[8]==0&&p[10]==128&&p[12]==0;
        }
        return valid;
    }
    void report()const{
        cout<<"Filtered";
        for(int i=0;i<6;i++)cout<<" "<<n[i];
        cout<<" profiles "<<profiles.size()<<" orders "<<orders.size()<<" unit classes "<<single.size()<<endl;
    }
};
}

namespace fiveunits{
using namespace unittrace120;
// The units modulo 16 have the same periods as before.
// Here both the shift and the power of rho are zero.
struct Trace : fourunits::Sieve {
    uint64_t final[2][6]{};
    void setup(int m){
        for(auto& s:step){
            int p=s.p;
            int t=m;
            if(p==3)t&=~1;
            if(p==5)t&=~2;
            F z=one;
            for(int i=2;i<11;i++)if(t>>(i-2)&1)z=mododd(prod(z,generators[i]),p);
            s.scan=s.tests[t!=m].data();
            for(int b=0;b<2;b++){
                F u=mododd(radical(z),p);
                for(int k=0;k<8;k++)s.base[b][eta[k]]=u[k];
                z=mododd(prod(z,prod(generators[7],generators[7])),p);
            }
        }
    }
    F odd_value(E7 a,int b,int p){
        F z=one;
        for(int i=0;i<9;i++)if(mask>>i&1)z=mododd(prod(z,generators[i+2]),p);
        if(b)z=mododd(prod(z,prod(generators[7],generators[7])),p);
        for(int k=0;k<7;k++)z=mododd(prod(z,powodd(E[k],a[k],p)),p);
        return z;
    }
    void last(E7 a,int b){
        auto& u=final[mask==109];++u[2];
        F z=mul(base_m(mask,64),power(generators[7],2*b,64),64);
        for(int k=0;k<7;k++)z=mul(z,power(E[k],a[k],64),64);
        if(radical(z)[4]%64)return;
        ++u[3];
        if(tr(z)%32!=16)return;
        ++u[4];
        if(mask==109){
            F v=odd_value(a,b,49);assert(tr(v)%7==0);
            int h=0;
            for(int g=1;g<8;g++)if(mododd(v+act(g,v),7)==F{})h|=1<<g;
            assert(h==(1<<5));
            if(!(tr(v)%49))++u[5];
            assert(bad49(v));
            return;
        }
        assert(mask==6);
        F v=odd_value(a,b,9);
        assert(!(tr(v)%3));
        if(tr(v)%9)return;
        ++u[5];
        F inv=powodd(v,71,9);
        assert(mododd(prod(v,inv),9)==one);
        for(int k=1;k<8;k++)for(int g=1;g<=k;g++){
            F a=mododd(prod(act(k,v),act(g,v)),9);
            if(tr(mododd(prod(a,inv),9))%9)return;
        }
        assert(false);
    }
    void lift(int j,E7 a,int b){
        if(j==L){last(a,b);return;}
        auto& S=step[j];
        F u=S.eval(S.base[b],a);
        for(int i=0;i<int(S.shifts.size());i++){
            auto& v=S.scan[i];ll d=0;
            for(int h=0;h<8;h++)d+=ll(u[h])*v[h];
            if(d%S.p)continue;
            E7 y;for(int k=0;k<7;k++)y[k]=a[k]+S.shifts[i][k];
            lift(j+1,y,b);
        }
    }
    void check(const set<four120::Class>& pending){
        start();identities();f=0;tag=2;
        for(auto& [m,z]:pending){
            assert(!(radical(z)[4]%16));
            F u=power(base_m(m,16),95,16);
            auto key=pack4(normal(mul(u,z,16),16));
            exponents.targets.insert(key);wanted.insert({m,key});
        }
        exponents.run();frames();
        for(int i=0;i<7;i++)assert(scalar_unit(powodd(E[i],step[L-1].q[i],9),3));
        int old=-1;set<Target> used;
        for(auto [m,key]:wanted){
            ++final[m==109][0];
            F b{};for(int i=0;i<8;i++)b[i]=key>>(4*i)&15;
            F z=normal(mul(b,base_m(m,16),16),16);
            uint32_t canon=pack4(z);
            for(int g=1;g<8;g++)canon=min(canon,pack4(normal(act(g,z),16)));
            if(!used.insert({m,canon}).second)continue;
            ++final[m==109][1];
            if(m!=old){setup(m);old=m;}
            mask=m;
            for(auto& [a,u]:exponents.by.at(key))lift(0,a,u);
        }
        for(int m:{6,109}){
            cout<<"Unit mask "<<m;
            for(auto t:final[m==109])cout<<" "<<t;
            cout<<endl;
        }
    }
};
}

#ifndef OCTMULTIFIVECASE_INCLUDE
int main(){
    using namespace fivecase;
    prepare();six120::C.init();next120::cuts("octmultinext.txt");
    Coarse c(4,0);Filter F;
    for(auto& B:c.O){
        auto V=c.search(B);
        if(V.empty())continue;
        Odd L(4,0,B);
        for(auto& a:V)if(!F.pass(L,a).empty())F.orders.insert(B);
    }
    c.report();F.report();
    fiveunits::Trace().check(F.single);
}
#endif
