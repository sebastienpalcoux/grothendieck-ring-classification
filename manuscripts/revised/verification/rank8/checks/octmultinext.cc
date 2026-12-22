// Precision eight for Q(sqrt(2),sqrt(3),sqrt(5)).
// c++ -std=c++17 -O3 octmultinext.cc -o octmultinext
#ifndef OCTMULTINEXT_INCLUDE
#define OCTMULTIUNITS_INCLUDE
#include "octmultiunits.cc"
#endif
#include <fstream>
namespace next120 {
using namespace global120;
constexpr int q=8;
struct Extensions {
    int q,h;
    F r;
    set<Basis> seen;
    set<Basis>& result;
    Extensions(int q,int h,F r,set<Basis>& R):q(q),h(h),r(r),result(R){}
    int form(F a,F b)const{return pairing(mul(r,a,4*q),b);}
    void visit(const Lattice& L,int length){
        if(length==h){result.insert(L.a);return;}
        if(!seen.insert(L.a).second)return;
        array<int,8> mask{};
        for(int i=0;i<8;i++)for(int j=0;j<8;j++){
            int z=form(L.a[i],L.a[j]);
            assert(z%q==0);
            if(L.a[i][j]&1)mask[i]|=1<<j;
            if((z/q)%2)mask[i]|=1<<(8+j);
        }
        int syndrome=0;
        for(int t=1;t<256;t++){
            syndrome^=mask[ord2(t)];
            if(syndrome)continue;
            F v{};int g=t^(t>>1);
            for(int i=0;i<8;i++)if(g>>i&1)v=v+L.a[i];
            v=half(v);
            if(!scalar(v)||form(v,v)%q)continue;
            Lattice K=L;
            assert(K.add(v)&&K.length()==length-1);
            if(!K.contains(mul(v,v,q)))continue;
            bool ok=true;
            for(F a:L.a)if(!K.contains(mul(v,a,q))){ok=false;break;}
            if(ok)visit(K,length-1);
        }
    }
    void generate(Lattice L,int j){
        F t=power(piK,4-j,2*q);
        F b=power(half(mul(r,t,2*q)),6*q-1,q);
        for(int g=0;g<8;g++){
            F v=half(mul(residue(act(g,r),2*q),t,2*q));
            L.add(mul(b,v,q));
        }
        bool change=true;
        while(change){
            change=false;
            for(F a:Basis(L.a)){
                if(!scalar(a))return;
                for(F b:Basis(L.a)){
                    if(form(a,b)%q)return;
                    change|=L.add(mul(a,b,q));
                }
            }
        }
        assert(L.length()>=h);
        visit(L,L.length());
    }
};
set<Basis> orders(const set<F>& W,int j){
    int h=12-j;
    Lattice L(q);
    for(F a:basis)L.add(mul(a,power(piK,h),q));
    set<Basis> out;
    for(F w:reduce(W,Data(j,q))){
        F r=mul(power(rho,j,2*q),w,2*q);
        Extensions(q,h,r,out).generate(L,j);
    }
    return out;
}
struct Vacuum {
    Seven k;
    F a,b;
    Vacuum(Column c):k(c.k){
        for(int i=0;i<8;i++){
            a[i]=rem2(pairing(c.gamma,basis[i]),16);
            b[i]=rem2(pairing(c.second,basis[i]),16);
        }
    }
};
using Key=array<uint64_t,2>;
int dot(F a,F b){return inner_product(a.begin(),a.end(),b.begin(),0);}
using Tests=array<F,64>;
bool value(const Vacuum& c,const Tests& U,Key& k){
    k={};
    for(int i=0;i<64;i++){
        int x=dot(c.a,U[i]);
        int y=dot(c.b,U[i]);
        if((x|y)&7)return false;
        k[0]|=uint64_t((x>>3)&1)<<i;
        k[1]|=uint64_t((y>>3)&1)<<i;
    }
    return true;
}
struct Pairs {
    vector<Vacuum> C,B;
    Pairs(int j){
        for(auto c:columns(q,j,false))C.emplace_back(c);
        for(auto b:columns(q,j,true))B.emplace_back(b);
    }
    vector<Pair> get(const Basis& T)const{
        Tests U,Q;
        for(int i=0;i<64;i++){
            F a=residue(act(i/8,T[(i+1)%8]),16);
            U[i]=a; Q[i]=residue(act(5,mul(a,a,16)),16);
        }
        map<Key,vector<Seven>> by_key;
        Key k;
        for(auto& c:C)if(value(c,U,k)){
            assert(value(c,Q,k));
            by_key[k].push_back(c.k);
        }
        vector<Pair> out;
        if(by_key.empty())return out;
        for(auto& b:B)if(value(b,U,k)){
            auto it=by_key.find(k);
            if(it==by_key.end())continue;
            for(Seven c:it->second){
                if(max(2*c[6],-4*c[6])>q+b.k[6])continue;
                bool ok=true;
                for(int i=0;i<6;i++)if(abs(c[i])+abs(b.k[i])>q)ok=false;
                if(!ok)continue;
                Pair r;
                for(int i=0;i<7;i++){r[i]=2*c[i];r[7+i]=2*b.k[i];}
                out.push_back(r);
            }
        }
        return out;
    }
};
Pair absolute(Pair x){
    for(int k:{0,1,3,4,5,7,8,10,11,12})x[k]=abs(x[k]);
    return x;
}
}
namespace next120 {
vector<Cut> line,plane;
array<vector<Cut>,21> mixed;
void cuts(const char* path){
    // Rows x,y,t scaled by 4 for preliminary support inequalities.
    int grid[][3]={{8,4,0},{4,4,0},{6,3,4},{12,0,4},{24,12,4},{6,4,4},{39,0,4},
       {6,39,4},{0,4,0},{4,0,0},{6,2,4},{36,11,4},{6,5,4},{6,6,4},
       {26,15,4},{28,16,4},{20,20,4},{36,24,4},{39,27,4}};
    for(auto& r:grid)line.emplace_back(r[0]*S/4,r[1]*S/4,r[2]*S/4,0);
    int support[][3]={{2,0,0},{8,2,1},{8,2,2},{6,3,4},{8,5,4},
                    {10,6,6},{18,10,2},{18,11,2}};
    for(int i=0;i<7;i++)for(int j=0;j<3;j++){
        Coeff A{},B{};
        if(!j)A[i]=S;else B[i]=(j==1?S:-S);
        for(auto& r:support)mixed[3*i+j].emplace_back(r[0]*S/2,r[1]*S/2,0,r[2]*S/2,A,B);
    }
    ifstream f(path);assert(f);
    ll x,y,t,z;
    while(f>>x>>y>>t){
        assert(max({abs(x),abs(y),abs(t)})<=1100000);
        Coeff A{},B{};
        for(int i=0;i<7;i++){
            assert(f>>z);assert(abs(z)<=50000);
            A[i]=-z*z;B[i]=20000*z;
        }
        plane.emplace_back(10000*x,10000*y,10000*t,0,A,B);
    }
    assert(f.eof()&&!plane.empty());
}
constexpr int D=64; // scaling factor of the mass variables
ll numerator(const Cut& c,const Pair& x,const M* V=nullptr){
    ll f=6*D*c.base;
    for(int i=0;i<6;i++){
        auto [p,q,u,v]=c.ray[i];
        int X=4*x[i],Y=4*x[i+7];
        int a=abs(X),b=abs(Y);
        if(V){a=(*V)[2*i+1];b=(*V)[2*i+2];}
        else if(p+q<u+v)a=D-b;
        else b=D-a;
        f+=3*((a+X)*p+(a-X)*q+(b+Y)*u+(b-Y)*v);
    }
    auto ray=c.ray[6];
    int r=4*x[6],v=4*x[13];
    auto odd=[&](int t){
        return 2*(t+2*r)*ray[0]+4*(t-r)*ray[1]+6*(t-v)*ray[2];
    };
    return f+(V?odd((*V)[0]):min(odd(max({r,-2*r,v})),odd((D+v)/2)));
}
ll lower(const Cut& c,const Pair& x,const M* V=nullptr){
    return divide_down(numerator(c,x,V),48*D)-1;
}
ll initial(const Pair& x){
    ll l=0;
    for(auto& c:line){
        ll v=lower(c,x);
        if(v*7>c.t+7)return -1;
        if(c.t)l=max(l,v);
    }
    assert(l>=9600000);
    ll bound=0;
    for(int i=0;i<7;i++){
        ll z[3]={-100*S,-100*S,-100*S};
        for(int j=0;j<3;j++)for(auto& c:mixed[3*i+j])z[j]=max(z[j],lower(c,x));
        z[0]=max(z[0],S/196);
        if(z[1]+z[2]>0)return -1;
        ll a=-min(z[1],z[2]);
        assert(a<2*S);
        bound+=(a*a+z[0]-1)/z[0];
    }
    assert(bound<39*S/10);
    return l;
}
ll energy(ll l){
    assert(l>=950&&l*7<10000);
    return 7*S-300000*l-12LL*isqrt(l*(10000-6*l)*S);
}
ll upper(const Cut& c,ll l,ll B){
    return max(B+c.t*l/10000,S+(c.t+6)/7)+2;
}
bool initial_pass(const Pair& x){
    ll l=initial(x);if(l<0)return false;
    l=l/10000-1;
    ll B=energy(l);
    for(auto& c:plane)if(lower(c,x)>upper(c,l,B))return false;
    return true;
}
// The Gram congruences, using scale 64 for all masses.
Rows<16> mass_gram(const Basis& T){
    constexpr int modulus=1<<20;
    vector<pair<F,F>> W;
    for(F a:T){
        W.push_back({radical(2*a),F{}});
        W.push_back({radical((-1)*prod(a,a)),radical(act(5,a))});
    }
    Rows<16> R;
    for(auto& A:W)for(auto& B:W)for(int g=0;g<8;g++){
        ll u[8],v[8],w[8];
        for(int i=0;i<8;i++){
            ll f=sign(eta[i],g)*rad[i];
            u[i]=f*A.first[i]*B.first[i];
            v[i]=f*A.second[i]*B.second[i];
            w[i]=f*A.first[i]*B.second[i]+f*A.second[i]*B.first[i];
        }
        M row{};
        row[0]=rem2(4*u[1]+16*v[1],modulus);
        for(int i=2;i<8;i++){
            int d=i<4?4:8;
            row[2*i-3]=rem2((8/d)*u[i],modulus);
            row[2*i-2]=rem2((32/d)*v[i],modulus);
        }
        row[13]=rem2(4*u[1]+8*w[1],modulus);
        row[14]=rem2(-8*v[1],modulus);
        row[15]=rem2(8*(u[0]+v[0]+w[0]),modulus);
        R.push_back(row);
    }
    for(int i=13;i<16;i++){
        M r{};r[i]=4096;R.push_back(r);
    }
    auto H=echelon(R,modulus);
    // Every 4096 times a coordinate row belongs to the span.
    for(int i=0;i<16;i++){
        M r{};r[i]=4096;
        for(int j=i;j<16;j++){
            assert(r[j]%H[j][j]==0);
            int z=r[j]/H[j][j];
            for(int k=j;k<16;k++)r[k]=rem2(r[k]-ll(z)*H[j][k],modulus);
        }
        assert(r==M{});
    }
    return H;
}
struct Stats {
    ll count=0,init=0,types=0,mass=0,arch=0;
};
using Fixed=array<ll,14>;
struct Masses{
    const Pair x;
    M lo{},hi{},a{};
    const Rows<16>& H;
    Stats& totals;
    vector<Fixed> prune;
    vector<M> survived;
    Masses(Pair x,const Rows<16>& H,Stats& totals):x(x),H(H),totals(totals){
        int r=4*x[6],v=4*x[13];
        lo[13]=hi[13]=r;lo[14]=hi[14]=v;lo[15]=hi[15]=D;
        lo[0]=max({r,-2*r,v});hi[0]=(D+v)/2;
        for(int k=0;k<6;k++){
            lo[2*k+1]=4*abs(x[k]);lo[2*k+2]=4*abs(x[k+7]);
            hi[2*k+1]=D-lo[2*k+2];hi[2*k+2]=D-lo[2*k+1];
        }
        for(auto& c:line){
            Fixed r{};
            r[13]=numerator(c,x,&lo)-48*D*(c.t/7+3);
            for(int i=0;i<13;i++){
                M z=lo;z[i]++;
                r[i]=numerator(c,x,&z)-numerator(c,x,&lo);
                r[13]-=r[i]*lo[i];
            }
            prune.push_back(r);
        }
        recurse(15);
    }
    bool impossible(int j)const{
        for(auto& c:prune){
            ll f=c[13];
            for(int i=0;i<13;i++)
                f+=i<=j?min(c[i]*lo[i],c[i]*hi[i]):c[i]*a[i];
            if(f>0)return true;
        }
        return false;
    }
    void full(){
        totals.mass++;
        ll l=0;
        for(auto& c:line){
            ll r=lower(c,x,&a);
            if(7*r>c.t+7)return;
            if(c.t)l=max(l,r);
        }
        l=l/10000-1;
        ll b=energy(l);
        for(auto& c:plane)if(lower(c,x,&a)>upper(c,l,b))return;
        totals.arch++;
        survived.push_back(a);
    }
    void recurse(int j){
        if(j<0){full();return;}
        if(j<=11&&impossible(j))return;
        ll w=0;
        for(int i=j+1;i<16;i++)w+=ll(H[j][i])*a[i];
        int d=min(4096,H[j][j]);
        if(w%d)return;
        int step=4096/d;
        int u=j<13&&j%2?D-a[j+1]:hi[j];
        for(int v=lo[j]+rem2(-w/d-lo[j],step);v<=u;v+=step){
            a[j]=v;
            recurse(j-1);
        }
    }
};
}
namespace next120 {
// Vacuum coefficients of higher rotations. D0 applied to the eight
// reported coordinates gives 8 times the two tuples in the zeta basis.
constexpr Basis D0={{
    {0,0,0,0,0,0,4,4}, {0,0,1,1,1,1},
    {2,2}, {0,0,-1,-1,1,1},
    {0,0,0,0,0,0,-4,4}, {0,0,1,-1,1,-1},
    {2,-2}, {0,0,-1,1,1,-1}
}};
F zeta1024(){
    int c=1;
    while((1+15*c*c)%4096)c+=4;
    return residue(half(basis[3]-3*x-c*prod(2*phi-one,5*x-basis[3])),1024);
}
array<Basis,2> lin(){
    array<Basis,2> L{};
    F z=zeta1024();
    assert(power(z,4,1024)==residue((-1)*one,1024));
    for(int i=0;i<8;i++){
        F a{},b{};
        for(int l=0;l<4;l++){
            a=a+D0[l][i]*power(z,l,1024);
            b=b+D0[l+4][i]*power(z,l,1024);
        }
        b=act(4,b);
        F h[2]={prod(phi,a)+prod(one-phi,b),a+b};
        for(int k=0;k<2;k++)for(int r=0;r<8;r++)
            L[k][r][i]=rem2(pairing(basis[r],h[k]),1024);
    }
    return L;
}
int denom(int t){return 1<<max(t-1,0);}
template<int r> struct Higher {
    static constexpr int n=8*(r+1),mod=64<<r;
    Rows<n> H;
    Higher(const Basis& T){
        static const auto L=lin();
        Rows<n> W;
        for(F u:T)for(int g=0;g<(r<4?8:1);g++){
            F a=residue(act(g,u),mod);
            Row<n> Z[2]{};
            for(int j=0;j<=r;j++){
                int h=r-j,k=j==0?0:h+1;
                for(int l=0;l<2;l++){
                    F v{};
                    for(int i=0;i<8;i++)v=v+a[i]*L[l][i];
                    v=residue(v,mod);
                    for(int i=0;i<8;i++)Z[l][8*k+i]=v[i]*denom(h);
                }
                a=residue(act(5,mul(a,a,mod)),mod);
            }
            for(auto& row:Z)W.push_back(row);
        }
        for(auto d:D0){
            Row<n> z{};
            for(int i=0;i<8;i++)z[i]=d[i]*(mod/16);
            W.push_back(z);
        }
        H=echelon(W,mod);
    }
    struct Solver {
        const Rows<n>& H;
        F lo,hi,v{};
        Row<7> b{};
        vector<F> result;
        void rec(int i){
            if(i<0){result.push_back(v);return;}
            int z=b[i];
            for(int k=i+1;k<7;k++)z+=H[i][k]*v[k];
            int d=H[i][i];
            if(z%d)return;
            int m=mod/d;
            for(int x=lo[i]+rem2(-z/d-lo[i],m);x<=hi[i];x+=m){
                v[i]=x;rec(i-1);
            }
        }
        Solver(const Rows<n>& H,int l,const array<F,r>& previous,F lo,F hi):H(H),lo(lo),hi(hi){
            Row<n> known{};
            v[7]=known[7]=l?0:q;
            for(int t=0;t<r;t++){
                int c=t&&((l/denom(t))%2)?1:-1;
                for(int i=0;i<8;i++)known[8*(t+1)+i]=c*previous[t][i];
            }
            for(int i=n-1;i>=0;i--){
                int f=inner_product(H[i].begin()+7,H[i].end(),known.begin()+7,0);
                if(i<7)b[i]=f;
                else if(f%mod)return;
            }
            rec(6);
        }
    };
    vector<F> get(int l,const array<F,r>& prev,F lo,F hi)const{
        return Solver(H,l,prev,lo,hi).result;
    }
};
int up(int n,int d){return -int(divide_down(-n,d));}
int down(int n,int d){return int(divide_down(n,d));}
struct Rotation {
    Higher<2> H2;
    Higher<3> H3;
    Higher<4> H4;
    Rotation(const Basis& T):H2(T),H3(T),H4(T){}
    int stage(const Pair& x,const M& a)const{
        F X{},Y{},s{},delta{},radius{};
        for(int i=0;i<7;i++){
            X[i]=x[i]/2;
            Y[i]=i==6?x[13]/2:x[i+7];
            if(i<6){
                s[i]=D-a[2*i+1]-a[2*i+2];
                delta[i]=a[2*i+1]-a[2*i+2];
            }else s[i]=D-2*a[0]+a[14];
            radius[i]=isqrt((i==6?1:i<2?4:8)*s[i]*s[i])/8;
        }
        X[7]=Y[7]=q;
        F lo=(-1)*radius,hi=radius;
        lo[6]=up(D-2*s[6],8);hi[6]=down(D-s[6],8);
        auto N=H2.get(0,{X,Y},lo,hi);
        if(N.empty())return 0;
        F min_sq{};
        for(int i=2;i<6;i++){
            min_sq[i]=100000;
            for(F n:N)min_sq[i]=min(min_sq[i],n[i]*n[i]);
        }
        lo=(-1)*radius;hi=radius;
        for(int i:{0,1}){
            lo[i]=up(2*delta[i],8);
            hi[i]=down(2*delta[i],8);
        }
        auto Ms=H2.get(1,{X,Y},lo,hi);
        int step=1;
        for(F m:Ms){
            bool bad=false;
            for(int i=2;i<6;i++)if((min_sq[i]+m[i]*m[i])*8>s[i]*s[i])bad=true;
            if(bad)continue;
            step=max(step,2);
            for(int i=0;i<7;i++){
                int f=(i==6?1:2)*s[i];
                int y=(2<=i&&i<6)?2*delta[i]:0;
                lo[i]=up(y-f,8);hi[i]=down(y+f,8);
            }
            for(F u:H3.get(1,{X,Y,m},lo,hi)){
                step=max(step,3);
                for(int i=0;i<7;i++){
                    if(i==6||i<2){
                        int w=(i==6?1:2)*s[i]-8*abs(u[i]);
                        lo[i]=up(-w,8);hi[i]=down(w,8);
                    }else{
                        int y=(8*u[i]-4*delta[i])*(i>=4?-1:1);
                        lo[i]=up(y,8);hi[i]=down(y,8);
                    }
                }
                for(F v:H3.get(3,{X,Y,m},lo,hi)){
                    step=max(step,4);
                    assert(s==F{});
                    lo=hi=F{};
                    bool ok=true;
                    for(int l:{1,3,5,7})
                        if(H4.get(l,{X,Y,m,l%4==1?u:v},lo,hi).empty()){ok=false;break;}
                    if(ok)return 5;
                }
            }
        }
        return step;
    }
};
}
namespace next120 {
constexpr int modulus=4096;
using Equation=Row<33>;
using Conditions=Rows<9>;
F trace_form(F u){
    F v{};
    for(int i=0;i<8;i++)v[i]=pairing(basis[i],u);
    return v;
}
F radical_form(int k){
    F v{};
    for(int i=0;i<8;i++)v[i]=radical(basis[i])[k];
    return v;
}
F odd_form(int k){
    int W[4][4]={{4,2,2,1},{0,2,0,1},{0,0,2,1},{0,0,0,1}};
    F v{};
    int g=eta[k];
    for(int i=0;i<4;i++){
        v[i]=W[(g&1)+2*(g>>2)][i];
        v[i+4]=sign(g,2)*v[i];
    }
    return v;
}
Rows<33> parity(const Basis& T){
    Rows<33> E;
    for(auto a:T)for(int g=0;g<8;g++){
        F z=residue(act(g,a),16);
        F t=trace_form(z),b=trace_form(mul(z,z,16));
        Equation p{},q0{};
        for(int i=0;i<8;i++){
            p[i+8]=t[i]*(modulus/16);
            p[i+16]=-b[i]*(modulus/16);
            q0[i+16]=t[i]*(modulus/8);
        }
        E.push_back(p);E.push_back(q0);
    }
    for(int i=0;i<8;i++){
        Equation p{};
        p[16+i]=modulus/8;p[24+i]=-modulus/8;
        E.push_back(p);
    }
    return echelon(E,modulus);
}
int signum(int v){return (v>0)-(v<0);}
Conditions arithmetic(Rows<33> E,const Pair& x,const M& a,bool force){
    auto put=[&](F o,F y,F b,int c=0){
        Equation z{};
        for(int i=0;i<8;i++){
            z[i]=o[i];z[i+8]=y[i];z[i+16]=b[i];
        }
        z[32]=c;E.push_back(z);
    };
    assert(x[13]==16&&a[0]==64);
    put(odd_form(0),{},{},-1);
    put({},trace_form(one),{},-8);
    put({},{},trace_form(one),-8);
    F f=radical_form(1);
    put(16*odd_form(1),f,{});
    if(x[6]==-8)put({},(-1)*f,2*f);
    int u[]={-2,-2,4,4,-4,-4};
    for(int i=0;i<6;i++){
        assert(a[2*i+1]+a[2*i+2]==64);
        F r=radical_form(2+i);
        if(!a[2*i+1])put({},{},r);
        if(!a[2*i+2])put({},r,{});
        if(4*abs(x[i])==a[2*i+1]&&4*abs(x[i+7])==a[2*i+2]){
            put(16*odd_form(2+i),(-u[i]/2*sign(5,label[i])*signum(x[i+7]))*r,
                (-u[i]*signum(x[i]))*r);
        }
    }
    if(force)put({},3*radical_form(6),{},4);
    auto H=echelon(E,modulus);
    Conditions out;
    for(int i=24;i<33;i++){
        Row<9> z{};
        for(int j=0;j<9;j++)z[j]=H[i][24+j];
        out.push_back(z);
    }
    return out;
}
struct Lift {
    set<F> beta;
    map<Conditions,bool> cache;
    Lift(const set<F>& W,int j){
        F t=power(rho,j,8);
        for(F w:W)for(int l:{1,3,5,7})beta.insert(residue(l*mul(w,t,8),8));
    }
    bool exists(const Conditions& E){
        auto it=cache.find(E);
        if(it!=cache.end())return it->second;
        for(F b:beta){
            bool ok=true;
            for(auto& r:E){
                int z=inner_product(b.begin(),b.end(),r.begin(),r[8]);
                if(z%modulus){ok=false;break;}
            }
            if(ok)return cache[E]=true;
        }
        return cache[E]=false;
    }
};
void support(const Basis& T,bool pair){
    Rows<2> W;
    for(F a:T)for(int g=0;g<8;g++){
        F r=radical(act(g,a));
        if(pair){
            W.push_back({r[6],-r[7]});
            W.push_back({0,2*r[7]});
        }else W.push_back({r[4],0});
    }
    auto H=echelon(W,modulus);
    for(int u:{1,-1}){
        Row<2> v={4,pair?u*4:0};
        for(int i=0;i<2;i++){
            assert(v[i]%H[i][i]==0);
            int t=v[i]/H[i][i];
            for(int j=i;j<2;j++)v[j]=rem2(v[j]-ll(t)*H[i][j],modulus);
        }
        assert(v[0]==0&&v[1]==0);
    }
}
int classify(int j,const Pair& x,const M& a){
    Row<6> A{},X{},Y{};
    for(int i=0;i<6;i++){
        A[i]=a[2*i+1];X[i]=abs(x[i]);Y[i]=abs(x[i+7]);
    }
    if(j==2){
        assert((A==Row<6>{64,64,0,64,64,64}));
        return 3;
    }
    if(x[6]==-8){
        assert((A==Row<6>{32,64,64,64,32,32}));
        assert(!Y[4]&&!Y[5]);
        return 0;
    }
    if(x[6]==-4){
        assert((A==Row<6>{64,0,32,64,64,32}));
        assert((X==Row<6>{8,0,8,0,0,8}));
        assert((Y==Row<6>{0,16,8,0,0,8}));
        return 1;
    }
    assert((A==Row<6>{64,32,0,64,64,64}));
    assert(x[6]==0&&x[9]==-16);
    return 2;
}
void check(int j,const set<F>& W){
    auto O=orders(W,j);
    Pairs P(j);Lift L(W,j);Stats totals;
    map<Pair,bool> qual;
    ll signed_cases=0,levels[6]={},shape[4]={};
    for(const Basis& T:O){
        map<Pair,vector<Pair>> by;
        for(Pair x:P.get(T)){
            totals.count++;
            Pair y=absolute(x);
            if(!qual.count(y))qual[y]=initial_pass(y);
            if(!qual[y])continue;
            totals.init++;
            by[y].push_back(x);
        }
        if(by.empty())continue;
        auto H=mass_gram(T);Rotation R(T);
        auto E=parity(T);
        for(auto& [y,Z]:by){
            totals.types++;
            for(auto& m:Masses(y,H,totals).survived)for(auto& x:Z){
                signed_cases++;
                int stage=R.stage(x,m);levels[stage]++;
                if(stage<5)continue;
                if(!L.exists(arithmetic(E,x,m,false)))continue;
                int k=classify(j,x,m);shape[k]++;
                if(k==0){
                    support(T,true);
                    assert(!L.exists(arithmetic(E,x,m,true)));
                }else if(k==2)support(T,false);
            }
        }
    }
    cout<<"j "<<j<<" orders "<<O.size()<<" pairs "<<totals.count
        <<" preliminary "<<totals.init<<" types "<<totals.types<<endl;
    cout<<"mass "<<totals.mass<<" spectral "<<totals.arch
        <<" signed "<<signed_cases<<" R4 "<<signed_cases-levels[0]-levels[1]
        <<" R8 "<<levels[4]+levels[5]<<" R16 "<<levels[5]<<endl;
    cout<<"shapes";for(ll n:shape)cout<<" "<<n;cout<<endl;
}
}
#ifndef OCTMULTINEXT_INCLUDE
int main(int argc,char** argv){
    prepare();
    next120::cuts(argc>1?argv[1]:"octmultinext.txt");
    auto W=global120::classes(8);
    for(int j:{0,2})next120::check(j,W[j]);
}

#endif
