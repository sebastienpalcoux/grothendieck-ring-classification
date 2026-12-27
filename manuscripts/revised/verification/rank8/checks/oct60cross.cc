// The two orders H(a,1-a): second parity and three orbit moments.
#define OCT60_PACK_EXTRA
#include "oct60pack.cc"
#define OCT60_MOMENTS_EXTRA
#include "oct60moments.cc"

namespace cross {
using namespace moments;
using low::Row;
array<Witness,3> W;

// All off-induction rows of 64 C, with no restrictions on the masses.
void off(const Basis& H){
    Basis B;
    for(int j=0;j<8;j++)B[j]=mon(j);
    impose(B,64,[](F x){return x[0]+x[1]+x[2]+x[3];});
    for(auto v:H){
        F r[4],u[4];
        for(int j=0;j<4;j++){
            F a=expand(v,G[2*j]),b=expand(v,G[2*j+1]);
            r[j]=a+b;u[j]=a-b;
        }
        for(int i=0;i<8;i++){
            F l{},m{};
            for(int j=0;j<4;j++){
                l[j]=r[j][i];
                l[j+4]=(s*u[j])[i];
                m[j+4]=2*u[j][i];
            }
            impose(B,64,[&](F x){return dot(l,x);});
            impose(B,64,[&](F x){return dot(m,x);});
        }
    }
    for(auto w:B){
        int t=w[0]+w[2];
        assert(t%8==0);
        for(int j=0;j<4;j++)assert(!(w[j]%4)&&!rem(w[4+j]-t/8,2));
        assert(!rem(w[4]-w[6],4)&&!rem(w[5]-w[7],4));
        assert(!rem(w[4]+w[5]-w[6]-w[7]-t/2,8));
    }
}

// Two consequences of the vacuum congruences through R_4.
void fourth(const Basis& H){
    using namespace gg;
    Eq a;
    for(auto x:H){
        Triple t;
        t[0]=x;
        for(int i=1;i<3;i++)t[i]=act(3,prod(t[i-1],t[i-1]));
        vac(a,t);
    }
    for(int i=0;i<31;i++){
        Z row{};
        row[i]=(i<10||i==30)?512:512*32;
        a.push_back(row);
    }
    pivot(a);
    Z first{},second{};
    first[N+1]=first[V+1]=256;
    first[B+3]=1024;
    second[B+2]=second[B+3]=second[B+4]=1024;
    assert(a[N+1]==first&&a[B+2]==second);
}

void induction(const Basis& H){
    auto e=low::equations(H);
    int count=0,zero=0;
    Row lo={-32,-32,-32,-32,-32},hi={64,64,32,32,32};
    low::enumerate(e,lo,hi,nullptr,[&](const Row& r){
        if(!low::vacuum(r,20))return;
        Row l,t;
        for(int i=0;i<2;i++){l[i]=2*max(r[i],-2*r[i])-64;t[i]=64;}
        for(int i=2;i<5;i++){t[i]=64-2*abs(r[i]);l[i]=-t[i];}
        auto c=pack::row(r);
        low::enumerate(e,l,t,&r,[&](const Row& v){
            count++;
            assert(r[0]<=48||r[0]==64);
            assert(abs(r[1])==32&&(v[1]==0||v[1]==64));
            for(auto z:c)assert(!(z.a%4)&&(z.b&1));
            if(v[1]==0){assert(r[1]==32);zero++;return;}
            auto b=pack::row(v);
            int rhs=0;
            for(int g:{0,1,4,5}){
                auto ratio=pack::quot(c[g^1],c[g],512);
                rhs+=4*(b[g]*ratio).a;
            }
            assert(!rem(rhs,512));
        });
    });
    cout<<" "<<count<<" "<<zero;
}

// Lambda = q_* H by index. The projective unit chart has seven directions.
void units(const Basis& H,int a){
    assert(index2(H)==20&&degree(H)==1&&contains(H,2*(2*phi-one)));
    for(int i=0;i<8;i++)assert(contains(H,mon(i,32)));
    F q=a ? F{0,-1,-8,-3,-8,-1} : F{0,-3,-4,-1,-8,1,4,-4};
    assert(residue(q)==one&&test(H,q,64));
    Basis B;
    F gen=at_one(U.at(1791));
    for(int j=0;j<8;j++){
        B[j]=q*H[j];
        assert(test(H,B[j],64));
        for(F u:H)assert(contains(H,u*H[j]));
        F b=B[j]-expand(B[j],G[4]);
        F L=(j==0?one+(1-a)*(mon(2)+mon(6)):j==1?one:F{});
        assert(gain::div(b+expand(b,G[1])-16*L,32));
        for(int d=1;d<=4;d++)
            assert(positive_class(gen*(one+(1<<d)*H[j])));
    }
    // Membership in any of the six classes is invariant under 1+2H.
    map<int,F> adjust;
    for(auto [code,u]:U)if(!(code&256))adjust[code]=gen*inverse(at_one(u));
    assert(adjust.size()==6);
    int positive=0;
    for(int mask=0;mask<128;mask++){
        F y=B[0];
        for(int j=1;j<8;j++)if((mask>>(j-1))&1)y=y+B[j];
        bool pos=!(mask&2)&&!((mask^((1-a)*(mask>>3)))&1);
        for(auto [code,t]:adjust)assert(positive_class(y*t)==(pos&&code==1791));
        positive+=pos;
    }
    assert(positive==32);
    // The targets are M/2 times affine forms in the coordinates.
    F parity[3]={F{},mon(2),mon(1)+(1-a)*(mon(2)+mon(4))};
    int total=0;
    for(int i=0;i<3;i++){
        auto& w=W[i];
        auto grid=[&](auto& self,int j,F y,int left,int target)->void{
            if(j==8){
                w.checked++; total++;
                assert(!rem(w.eval(y,0)-target,w.m));
                return;
            }
            int cost=val(B[j]);assert(cost>0);
            for(int z=1;left>0;z++,y=y+B[j]){
                self(self,j+1,y,left,target);
                left-=cost+2*__builtin_ctz(z);
                if(parity[i][j])target=w.m/2-target;
            }
        };
        grid(grid,1,B[0],2*(__builtin_ctz(w.m)-1),w.m/2);
    }
    assert(total==264);
    cout<<" "<<positive<<" "<<total;
}


void grid(const Basis& H,int a){
    Basis A=sum_order(H);assert(A==H);
    for(Witness& w:W)w.checked=0;
    units(H,a);
    int n=0;
    for(int mask=0;mask<2187;mask++){
        F v=one;
        int h=1;
        for(int t=mask,j=1;j<8;j++,t/=3)
            if(t%3){v[j]=(t%3==1?1:-1);h++;}
        bool ok=true;
        for(int i=1;i<8;i++)if(v[i])for(int j=0;j<8;j++)
            if(v[product(i,j)]!=v[i]*v[j])ok=false;
        if(!ok)continue;
        n++;
        for(int k=1;k<12;k++){
            Basis B;
            for(int j=0;j<8;j++)B[j]=mon(j);
            F w=(k&1?pi:one);
            for(auto a:A)impose(B,64>>(k/2),[&](F x){return pairing(x,w*a);});
            impose(B,32768,[&](F x){return dot(w*x,tr);});
            for(int i=1;i<8;i++)if(v[i])
            for(int j=0;j<8;j++)impose(B,32768,[&](F x){
                return (expand(w*x,G[i])-v[i]*(w*x))[j];
            });
            if(chart(B))for(Witness& u:W){
                bool weighted=u.m==4096&&h==1&&(k==4||k==5);
                u.check(B,k,h,0,weighted);
            }
        }
    }
    cout<<" "<<n<<" "<<W[0].checked+W[1].checked+W[2].checked;
}

void run(){
    Basis raw{};
    for(int j=0;j<7;j++)for(int& a:raw[j])cin>>a;
    for(int j=0;j<10;j++){
        int k;cin>>k;
        for(int& a:U[k])cin>>a;
    }
    assert(cin&&U.size()==10);
    for(int i=0;i<3;i++){
        auto& w=W[i];
        int n;
        cin>>w.m>>n;
        constexpr int moduli[]={128,256,4096};
        assert(cin&&w.m==moduli[i]&&n>0&&n<=64);
        for(int j=0;j<n;j++){
            Term t;cin>>t.c>>t.word;
            assert(cin&&t.c>0&&t.c<w.m&&t.word>=0&&t.word<=7777);
            for(int k=t.word;k;k/=10)assert(k%10>=1&&k%10<=7);
            w.terms.push_back(t);
        }
    }
    assert((cin>>ws).eof());
    fu=raw;setup();gg::field();moments::classes(raw);
    for(int j=0;j<2;j++){
        cout<<j;
        Basis H=pack::order(j,1-j);
        grid(H,j);off(H);fourth(H);induction(H);cout<<endl;
    }
}
}
int main(){cross::run();}
