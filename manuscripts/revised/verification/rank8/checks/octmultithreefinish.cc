// Final test for three half masses at valuation seven.
#define OCTMULTITHREEGRAM_INCLUDE
#include "octmultithreegram.cc"
namespace threefinish120 {
using namespace threegram120;
using threegram120::Packet;

// The six coordinates have the indicated moduli.
using Key=array<int,6>;
constexpr Key modulus{16,32,32,64,64,32};
constexpr Key target{8,0,8,0,0,0};
Key sub(Key a,const Key&b){
    for(int i=0;i<6;i++)a[i]=rem2(a[i]-b[i],modulus[i]);
    return a;
}
F convert(four120::Z z){
    F c{};
    int i=0;
    for(U a:{z.a,z.b,z.c,z.d})c=c+int(a%64)*power(residue(top120::zeta8,64),i++,64);
    return residue(c,64);
}
using V8=array<F,8>;
V8 denominator(F c){
    auto a=local_row(c);
    V8 v;
    for(int i=0;i<8;i++)v[i]=convert(a[i].inv());
    return v;
}
Key test(F z,const V8&inv,const F&weights,bool induction){
    Key out{};
    auto iz=power(residue(z,64),383,64);
    assert(times2(iz,z,64)==::one);
    for(int i=0;i<8;i++){
        int w=weights[i];if(!w)continue;
        F f=times2(act(i,z),inv[i],64);
        F r=times2(act(i^1,z),act(i,iz),64);
        assert(residue(f,2)==::one&&residue(r,2)==::one);
        F s=times2(f,f,64);
        int a=w+32*(i==0&&induction);
        Key row{w*f[0],w*f[2],a*s[0],a*s[2],a*s[6],w*r[1]*f[1]};
        for(int j=0;j<6;j++)out[j]+=row[j];
    }
    return sub(out,{});
}

struct Lists{
   set<Key> all[2],leading[2];
   void add(F z,bool lead){
       // Allow both types, and all possible denominators, on either group.
       for(int t:{1,3})for(int d:{-1,0,1}){
           auto inv=denominator(F{0,8*d,0,0,0,0,2*t});
           for(int m:{0,1}){
               Key v=test(z,inv,m?F{2,0,2,0}:F{1,1,1,1},false);
               for(int s=1;s<16;s+=2){
                   Key a=v;
                   for(int i=0;i<6;i++)a[i]=rem2(a[i]*s*(i>=2&&i<=4?s:1),modulus[i]);
                   all[m].insert(a);
                   if(lead)leading[m].insert(a);
               }
           }
       }
   }
   void check(){
       for(int m:{0,1}){
           cout<<"Off "<<m<<" "<<all[m].size()<<" "<<leading[m].size()<<endl;
           for(auto&a:leading[m])assert(!all[m].count(sub(target,a)));
       }
   }
};

void run(const char*projections,const char*lifts,const char*pairs,const char*output){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(projections);
    ifstream f(lifts,ios::binary),g(pairs,ios::binary);
    ofstream out(output,ios::binary);assert(f&&g&&out);
    Signed s;
    set<int> ids,ord;
    set<Basis> lat;
    using Columns=map<int,set<F>>;
    map<pair<int,Basis>,Columns> patterns;
    int n=0;
    while(s.read(f)){
        auto p=Packet::read(g);
        auto&r=L.at(s.pos-1);
        int k=triple120::which(r);
        if(k){
            assert(!p.empty());
            int h=p[0].h;
            assert(h==1||h==6||h==7);
            for(auto&b:p)assert(b.h==h);
            patterns[{h,r.E}][k].insert(column(r,s));
        }else{
            assert(p.empty());s.write(out);++n;
            ids.insert(s.pos);ord.insert(r.id);lat.insert(r.E);
        }
    }
    assert(f.eof()&&g.get()<0);out.close();assert(out);
    auto t=half(prod(prod(rho,rho),prod(rho,rho)));
    auto u=times2(t,t,64);assert(res(u)==1);
    map<F,bool> alpha;
    map<int,array<int,4>> counts;
    Lists groups;
    for(auto&[a,cols]:patterns){
        auto&[h,E]=a;
        auto W=doubled(E);
        auto&count=counts[h];++count[0];
        set<F> beta;
        induction(W).each([&](F z){
            z=residue(z,16);
            if(six120::C.good(z,0,true))beta.insert(z);
            return false;
        });
        assert(!beta.empty());
        for(auto&[k,X]:cols){
            Kind q(k);
            F weights{};
            for(int i=0;i<8;i++){
                int b=4*((i==0)+(i==q.m))-sign(2,i);
                weights[i]=b*(sign(2,i)+sign(q.B,i)+sign(q.C,i)-8*(i==0));
            }
            for(auto&x:X){
                auto inv=denominator(x);count[1]++;
                for(auto&z:beta){
                    assert(times2(z,inv[0],2)==::one);
                    if(h==6)assert(test(z,inv,weights,true)==target);
                }
            }
        }
        int mask=0;
        for(int i=1;i<8;i++)if(sign(i^2,h)>0)mask|=1<<i;
        auto R=kernel(W,mask);
        for(int j=0;j<8;j++)cut(R);
        Slice S(R,8);
        S.each([&](F y){
            auto z=times2(u,residue(y,64),64);
            if(residue(z,2)!=::one||!six120::C.good(residue(z,16),0,false))return false;
            assert(residue(act(h,z)-sign(2,h)*z,64)==F{});
            auto p=second120::profile(residue(z,16),0,false);assert(p);
            bool l=leading2(p->first,p->second);
            ++count[2];if(l)++count[3];
            if(h==6)alpha[z]=l;
            else assert(!l);
            return false;
        });
    }
    for(auto&[h,c]:counts){
        cout<<"Stabilizer "<<h;for(int x:c)cout<<" "<<x;cout<<endl;
    }
    for(auto&[z,l]:alpha)groups.add(z,l);
    groups.check();
    cout<<"Remaining "<<n<<" "<<ids.size()<<" "<<ord.size()<<" "<<lat.size()<<endl;
}
}
#ifndef OCTMULTITHREEFINISH_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    threefinish120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
