// Two exterior columns at 8,40. Read octmultiwaveblock.records().
#define OCTMULTIWAVEBLOCK_INCLUDE
#include "octmultiwaveblock.cc"
namespace wave_end {
using namespace wave_block;
struct Dye{
 int flag=-1,t=-1,m=-1;
};
// Real signature, third-power type and twice the fifth mask plus parity.
Dye colourN(F z,int j){
    static map<pair<F,int>,Dye> memo;
    z=normal(z,16);
    auto [it,fresh]=memo.try_emplace(make_pair(z,j));
    if(fresh){
       auto& c=six120::C;
       for(int t:c.coarse[pack3(z)]){
           if(t&1)continue;
           auto& b=c.masks[t];
           auto w=normal(mul(z,b.inv,16),16);
           auto h=c.H.find(pack4(w));if(h==c.H.end())continue;
           assert(h->second.size()==1);
           int s=8;
           for(int k=0;k<8;k++){
               bool ok=true;
               for(int g=0;g<8;g++)
                   if((((b.sig>>g)^b.sig)&1)!=(sign(k,g)<0))ok=false;
               if(ok)s=k;
           }
           if(!s&&!c.good(z,2,true))continue;
           auto a=h->second.front().first;
           F u=mododd(prod(prod(a,b.a),powodd(rho,3*j,3)),3);
           int code=10000;
           for(int g=0;g<8;g++){
               int m=0;
               for(int x:normalodd(act(g,u),3))m=3*m+x;
               code=min(code,m);
           }
           int k=code==81?2:code==2214?4:code==82?6:0;
           if(k){
             F v=mododd(prod(prod(h->second.front().second,b.b),powodd(rho,15*j,5)),5);
             auto a=radical(v);int m=0;
             for(int l=0;l<8;l++)if(a[l]%5)m|=1<<eta[l];
             assert(it->second.flag<0);
             it->second={s,k,m*2+((t>>1)&1)};
           }
       }
    }
    return it->second;
}

struct Conditions {
    set<Basis> beta;
    map<tuple<Basis,int,int>,int> memo;
    void induction(const Basis&E){
       if(!beta.insert(E).second)return;
       auto v=generate(E);
       assert(!v.empty());
       for(auto&[z,t]:v){
           auto h=colourN(z,2);
           assert(h.flag==0&&h.t==t&&h.m==9);
           assert(rem2(radical(prod(z,prod(rho,rho)))[5],32)==16);
       }
    }
    void contact(Basis W,int mask,int n){
       auto [it,added]=memo.emplace(make_tuple(W,mask,n),0);
       if(!added)return;
       for(auto&r:W)r=2*r;
       auto R=strip(kernel(W,mask),2);
       assert(n%2==0&&2<=n&&n<=12);
       for(int k=2;k<n;k++)cut(R);
       // Replace division by rho^n with division by 2^floor(n/4) rho^(n mod 4).
       F h=prod(rho,rho);
       F t=half(prod(h,h));
       for(int k=0;k<n/4;k++)for(auto&r:R)r=times2(t,r,six120::P);
       Slice L(R,n%4);
       L.each([&](F z){
           auto col=colourN(z,n%4);
           if(col.flag>0&&col.m==9){
               assert(col.flag==6);
               it->second=1;
           }
           return false;
       });
    }
};
// Once u_3=u_7=0, generate rows meeting at least one of modes 2 and 6.
struct Outside{
    const Assignment& s;
    Tri<21> G;
    wave_rows::Bounds B;
    wave_rows::Rows rows;
    Tuple x{};
    int calls=0;
    Outside(const Assignment&s0,const Candidates&ca):s(s0),G(ca.G),B(ca.B){
       // Set the two u's to zero. Place x8,x40 at the end.
       Tri<21>K(wave_rows::M);
       for(auto r:G.A){
           swap(r[14],r[18]);swap(r[15],r[17]);K.add(r);
       }
       G=K;
       G.reduce();rec(6,0);
    }
    void rec(int j,int mask){
       ++calls;
       if(j<0){
           Mat a=encode(s.S,x);
           int n=PS::sval(a[0]);
           if(n<2||n>=28||n!=PS::sval(a[4]))return;
           for(int g=0;g<8;g++)a[g]=a[g].strip(2)*s.S.q0[g];
           if(s.M.test(a)&&!s.S.apply(a,true))rows.push_back(x);
           return;
       }
       auto p=[](int l){return l==2?6:l==6?2:l==3?5:l==5?3:l;};
       const auto&r=G.A[12+j];U y=0;
       for(int h=j+1;h<7;h++)y-=r[h+12]*x[p(h)];
       U d=r[12+j];if(y&(d-1))return;
       int step=wave_rows::M/d,z=(y&(wave_rows::M-1))/d;
       int j1=p(j);
       if(!z&&(j!=5||mask)){x[j1]=0;rec(j-1,mask);}
       int m=mask|(1<<j1),w=PS::size(m);
       for(int h=j+1;h<7;h++){
           int t=p(h);if(w*x[t]*x[t]>B.limit[t])return;
       }
       int hi=isqrt(B.limit[j1]/w),lo=!mask||PS::size(mask)<w?1:-hi;
       for(int t=lo+rem2(z-lo,step);t<=hi;t+=step)if(t){
           x[j1]=t;rec(j-1,m);
       }
    }
};
struct At2:Units{
    At2(Basis E):Units(E){
        a.clear();
        for(auto&r:E)r=2*r;
        Slice L(strip(kernel(E,254),2),2);
        L.each([&](F z){
            z=residue(z,16);int s=wave120::colour(z).signature;
            if(s>0&&s!=5)a.push_back(z);
            return false;
        });
    }
};

// For the exceptional shapes repeat the test of octmultiwavefull.cc
// with alpha of valuation two. Doubling c below offsets the division
// by two used there for a row of valuation six.
struct Exceptional {
    map<Basis,At2> units;
    map<Index,Targets> targets;
    set<pair<Index,Tuple>> tried;
    Signatures sig;
    int num=0;
    void run(const Candidates& v){
        ++num;
        auto& s=v.s;
        assert(s.u[off+A12+1]==D/2);
        assert(sig.get(s.E,170)==32);
        auto& a=units.try_emplace(s.E,s.E).first->second;
        Mat c=Match::vacuum(s);
        Tuple x{};
        for(int j=0;j<6;j++)x[j]=s.u[off+X12+j];
        Index idx{s.E,x};
        auto& T=targets.try_emplace(idx,a,c).first->second;
        Match q(v);
        assert(!q.passed.empty());
        for(auto& y:q.passed){
            assert(y.first==2&&y.second==2);
            // Distinct size-four rows have signature eta_5 by the preceding test.
            if(y.a!=y.b){
                assert(PS::size(support(y.a))==4&&PS::size(support(y.b))==4);
                assert(!(support(y.a)&~51)&&!(support(y.b)&~51));
                continue;
            }
            assert(PS::size(support(y.a))==4&&!(support(y.a)&~51));
            if(!tried.emplace(idx,y.a).second)continue;
            auto z=encode(s.S,y.a);
            for(auto&w:z)w=w*2;
            assert(!T.accepts(a,z,weights(c,z)));
        }
    }
};
struct Check {
    Conditions test;
    Exceptional other;
    map<int,Tri<21>> table;
    map<array<int,4>,int> sizes;
    array<int,3> stats{};
    ll total=0;
    void run(const Assignment&s){
        test.induction(s.E);
        auto it=table.find(s.id);
        if(it==table.end())it=table.emplace(s.id,common(s.b)).first;
        Candidates C(s,it->second);
        Outside rows(s,C);
        total+=rows.rows.size();
        bool different=false;
        for(auto&x:rows.rows){
            int a=abs(x[2]),b=abs(x[3]);
            assert(a||b);
            if((a==32)!=(b==32))different=true;
        }
        if(different){other.run(C);return;}
        int h=peak120::key(s.u)[0];
        assert(h==4||h==6||h==8);
        stats[h/2-2]++;
        for(auto&x:rows.rows){
            int a=abs(x[2]),b=abs(x[3]);
            if(a!=b){
                assert((a==64&&!b)||(b==64&&!a));continue;
            }
            assert(a==32);
            int n=PS::sval(encode(s.S,x)[0]);
            int m=0;
            for(int l=0;l<7;l++)if(x[l])m|=1<<l;
            int w=PS::size(m);assert(w==4||w==8);
            bool eight=true;
            for(int l=0;l<7;l++)if(8*x[l]*x[l]>C.B.limit[l])eight=false;
            if(eight)test.contact(s.E,254,n);
            if(w==4){
                int mask=4;
                for(int l=0;l<7;l++)if(x[l]){
                    int y=mask;
                    for(int j=0;j<8;j++)if(mask>>j&1)y|=1<<(j^2^label[l]);
                    mask=y;
                }
                test.contact(s.E,mask&254,n);
            }
            sizes[{w,n,eight,h}]++;
        }
    }
    void report(){
        cout<<"Outer "<<total<<" "<<table.size()<<" "<<test.beta.size()
            <<" "<<other.num<<" "<<other.units.size()<<" "<<other.targets.size()
            <<" "<<other.tried.size()<<endl;
        cout<<"Joint";for(int v:stats)cout<<" "<<v;cout<<endl;
        map<pair<int,int>,array<int,2>> summary;
        for(auto&[key,w]:test.memo){
            auto& c=summary[{get<1>(key),get<2>(key)}];++c[0];c[1]+=w;
        }
        for(auto&[key,c]:summary)
            cout<<"Tests "<<key.first<<" "<<key.second<<" "<<c[0]<<" "<<c[1]<<endl;
    }
};
void replay(istream& input){
    prepare();six120::C.init();
    for(auto&z:basis)assert(radical(prod(z,prod(rho,rho)))[5]%2==0);
    auto O=basefour::orders(5,2);
    Vac v(32,Basis{},Gram(32,Basis{},{}),3);
    Check test;
    // Only the order, the stable test space and E are used in this check.
    Signed r;
    map<int,Odd> L;
    while(r.read(input)){
        auto& b=O.at(r.id);
        auto& l=L.try_emplace(r.id,5,2,b).first->second;
        auto eq=l.H;
        Stable S(r.a,2,v);
        four120::Space M(5,S);assert(M.lambda()&&M.gamma());
        Assignment a{{2,r.id,b,v,r.a,r.E,l,eq},r.E,S,M,eq};
        test.run(a);
    }
    assert(input.eof());
    test.report();
}
}
int main(int argc,char**argv){
    assert(argc==2);
    ifstream f(argv[1]);assert(f);
    wave_end::replay(f);
}
