// The octic conductors 105 and 165. Compile with
// c++ -O3 -std=c++17 oct105165.cc -o oct105165
// Run as a child of oct105165.py. All powers of two here are at most 2048.
#ifdef NDEBUG
#error "This verifier requires assertions."
#endif
#include "verification.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using ll=int64_t;
using V=array<int,8>;
using H=array<V,8>;
using F=array<int,5>;
using Cut=array<ll,11>;
using Rows=vector<V>;
int d,fo;
V one={1,1,1,1,1,1,1,1};
H id,Gram,Fourier;
array<H,8> mtab;
vector<Cut> cuts;

int bit(int x){return x&-x;}
int rem(ll x,int m){return int(uint64_t(x)&(m-1));}
int inv(int a,int m){
    assert(a%2);
    int x=1;
    for(int j=1;j<m;j*=2)x=rem(ll(x)*(2-ll(x)*a),m);
    return x;
}
int plusg(int i,int j){return (i+j-2*(i&j&1))%8;}
int neg(int i){return (8-i+2*(i&1))%8;}
V trn(V a,int j){
    V b;
    for(int i=0;i<8;i++)b[plusg(i,j)]=a[i];
    return b;
}
V operator+(V a,V b){for(int i=0;i<8;i++)a[i]+=b[i];return a;}
V operator*(int c,V a){for(int&i:a)i*=c;return a;}
V mod(V a,int m){for(int&i:a)i=rem(i,m);return a;}
int trace(V a){return accumulate(a.begin(),a.end(),0);}
ll dot(V a,V b){
    ll t=0;
    for(int i=0;i<8;i++)t+=ll(a[i])*b[i];
    return t;
}
V gram(V a){
    V x;
    for(int i=0;i<8;i++)x[i]=int(dot(Gram[i],a));
    return x;
}
ll pairtr(V a,V b){return dot(gram(a),b);}
V mul(V a,V b,int m){
    array<ll,8> t{};
    for(int i=0;i<8;i++)if(a[i])for(int j=0;j<8;j++)if(b[j]){
        ll c=ll(a[i])*b[j];
        for(int k=0;k<8;k++)t[k]+=c*mtab[i][j][k];
    }
    V x;
    for(int i=0;i<8;i++)x[i]=rem(t[i],m);
    return x;
}
V inverse(V a,int m){
    assert(mod(a,2)==one);
    V v=one;
    for(int n=1;n<m;n*=2)v=mul(v,2*one+(-1)*mul(a,v,m),m);
    assert(mul(a,v,m)==one);
    return v;
}
V normed(V a,int m){return mod(inv(a[0],m)*a,m);}
int hc(int j,int i){
    int h=Fourier[j][i];
    return (j==2||j==3)?2*h:h;
}
void read_field(int expected,vector<pair<V,int>>& classes,Rows& units){
    int n,k;cin>>d>>n>>k;
    assert(d==expected);
    fo=d==21?7:6;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){
        for(int&x:mtab[i][j])cin>>x;
        Gram[i][j]=trace(mtab[i][j]);
    }
    for(int i=0;i<8;i++){
        id[i][i]=1;
        assert(mul(one,id[i],32)==id[i]);
        for(int j=0;j<8;j++){
            int u=((((j>=6?j-4:j)/2)*(i/2)+int(j>=6))%4);
            Fourier[j][i]=((j&i&1)?-1:1)*(u==0?1:u==2?-1:0);
        }
    }
    classes.resize(n);units.resize(7);cuts.resize(k);
    for(auto&[v,s]:classes){
        for(int&x:v)cin>>x;
        cin>>s;
    }
    for(auto&v:units)for(int&x:v)cin>>x;
    for(auto&w:cuts)for(auto&x:w)cin>>x;
    assert(cin);
}

// Upper triangular reduction of rows modulo m, retaining the relation
// (m/pivot) times a new pivot even when it has a nonzero tail.
template<size_t N>struct Tri {
    using Row=array<int,N>;
    array<Row,N> rows{};
    int m;
    explicit Tri(int modulus):m(modulus){
        for(size_t i=0;i<N;i++)rows[i][i]=m;
    }
    bool put(Row x){
        bool changed=false;
        for(size_t j=0;j<N;j++){
            int f=rem(x[j],m);
            if(!f)continue;
            auto& a=rows[j];
            int b=a[j],p=bit(f);
            if(p<b){
                int u=inv(f/p,m);
                for(size_t i=j;i<N;i++){
                    int v=rem(ll(u)*x[i],m);
                    x[i]=rem(a[i]-(b/p)*v,m);
                    a[i]=v;
                }
                changed=true;
            }else for(size_t i=j+1;i<N;i++)x[i]=rem(x[i]-(f/b)*a[i],m);
        }
        return changed;
    }
    void canonical(){
        for(size_t j=1;j<N;j++)for(size_t i=0;i<j;i++){
            int t=rows[i][j]/rows[j][j];
            if(t)for(size_t k=j;k<N;k++)
                rows[i][k]=rem(rows[i][k]-t*rows[j][k],m);
        }
    }
};
H span(V x,int m){
    Tri<8> t(m);
    for(int i=0;i<8;i++)t.put(trn(x,i));
    t.canonical();
    return t.rows;
}
bool moments(V a,int q){
    if(rem(trace(a),q))return false;
    V v=inverse(a,q);
    H b;
    for(int i=0;i<8;i++)b[i]=gram(trn(a,i));
    for(int i=1;i<8;i++){
        V u=mul(v,trn(a,i),q);
        for(int j=i;j<8;j++)if(rem(dot(u,b[j]),q))return false;
    }
    return true;
}
using Reps=map<H,V>;
void keep(Reps& rep,V x,int q){
    if(moments(x,q))rep.emplace(span(x,q),x);
}
// Generate the projected positive ideal classes and normalize at two.
array<Reps,9> weights(vector<pair<V,int>> const&C,Rows const&U){
    array<Reps,9> p;
    for(int sign:{-1,1}){
        set<V> values;
        for(auto const&[v,s]:C)if(sign==s)values.insert(v);
        for(V u:U)while(u!=one){
            set<V> next=values;
            for(V v:values)next.insert(normed(mul(v,u,32),32));
            values.swap(next);
            u=normed(mul(u,u,32),32);
        }
        for(int e:{4,5}){
            int q=1<<e;
            set<V> w;
            for(V a:values)if(rem(trace(a),q)==0)w.insert(mod(a,q));
            for(V a:w)if(moments(a,q)){
                if(d==21)assert(sign==-1);
                p[e].emplace(span(a,q),a);
            }
        }
    }
    for(int e=6;e<=8;e++){
        int q=1<<e;
        for(auto const&[a,b]:p[e-1])for(int t=0;t<128;t++){
            V x=b;
            for(int j=1;j<8;j++)if((t>>(j-1))&1)x[j]+=q/2;
            keep(p[e],x,q);
        }
    }
    assert(p[8].empty());
    if(d==21)assert(p[7].empty());
    return p;
}
bool testcut(Cut const& l,F x,F y,int Q){
    ll v=l[0]*Q;
    for(int j=0;j<5;j++)v+=l[j+1]*x[j]+l[j+6]*y[j];
    return v>=0;
}
bool arch(F x,F y,int Q){
    for(auto const& l:cuts)if(!testcut(l,x,y,Q))return false;
    return true;
}
void proper_blocks(){
    F y{2,2,2,2,2};
    for(int t=0;t<32;t++){
        F x;
        for(int j=0;j<5;j++)x[j]=(t>>j)&1?2:-1;
        if(x[3]==2)assert(!testcut(cuts[0],x,y,2));
        if(x[1]!=x[2])continue;
        if(d==21 && x[0]==2 && x[3]==x[4])
            assert(!testcut(cuts[0],x,y,2));
        if(d==33 && x[4]==2 && x[0]==x[3])
            assert(!testcut(cuts[1],x,y,2));
    }
}
V unpack(F x,int Q){
    V a=Q*one;
    for(int i=0;i<8;i++)for(int j=1;j<=5;j++)a[i]+=hc(j,i)*x[j-1];
    return a;
}
struct Character {V c;F x;};
using Weyl=map<H,vector<Character>>;
Weyl weyl(int q){
    int Q=q/4;
    Weyl w;
    F y{Q,Q,Q,Q,Q};
    // The three real harmonics and the two complex pairs can be
    // separated for the first two inequalities.
    struct Partial{int i,j;ll a,b;};
    vector<Partial> v;
    for(int i=-Q/2;i<=Q;i++)for(int j=-Q/2;j<=Q;j++)
        v.push_back({i,j,cuts[0][2]*i+cuts[0][3]*j,cuts[1][2]*i+cuts[1][3]*j});
    for(int u=-Q/2;u<=Q;u++)for(int r=-Q/2;r<=Q;r++)for(int s=-Q/2;s<=Q;s++){
        F x{u,0,0,r,s};
        ll z[2];
        for(int l=0;l<2;l++){
            auto& a=cuts[l];
            z[l]=Q*a[0]+u*a[1]+r*a[4]+s*a[5];
            for(int j=6;j<11;j++)z[l]+=Q*a[j];
        }
        for(auto const& p:v){
            if(z[0]+p.a<0||z[1]+p.b<0)continue;
            x[1]=p.i;x[2]=p.j;
            V c=unpack(x,Q);
            if(mod(c,4)!=2*one)continue;
            for(int& a:c)a/=2;
            assert(trace(c)==q);
            if(arch(x,y,Q)&&moments(c,q))w[span(c,q)].push_back({c,x});
        }
    }
    return w;
}

// Restricted central generators and their integral lattices.
struct Form {
    H h;
    int q;
    Form(V b,int q):q(q){
        for(int i=0;i<8;i++)h[i]=mod(gram(mul(id[i],b,q)),q);
    }
    bool zero(V x,V y)const{
        ll z=0;
        for(int i=0;i<8;i++)if(x[i])z+=x[i]*dot(h[i],y);
        return rem(z,q)==0;
    }
    bool isotropic(H const& r)const{
        for(int i=0;i<8;i++)for(int j=i;j<8;j++)if(!zero(r[i],r[j]))return false;
        return true;
    }
};
bool close_ring(Tri<8>& t,Form const& f){
    for(;;){
        if(!f.isotropic(t.rows))return false;
        H a=t.rows;
        bool more=false;
        for(int i=0;i<8;i++)for(int j=i;j<8;j++)more|=t.put(mul(a[i],a[j],f.q));
        if(!more){
            t.canonical();
            return true;
        }
    }
}
void add_ratios(Tri<8>& t,V b,V iv){
    for(int i=0;i<8;i++)t.put(mul(trn(b,i),iv,t.m));
}
Rows saturate(int mask){
    Rows t;
    for(int i=0;i<8;i++)if(mask&(1<<i))t.push_back(Fourier[i]);
    for(;;){
        bool change=false;
        for(int j=1;j<(1<<t.size());j++){
            V a{};
            int h=0;
            for(int k=0;k<int(t.size());k++)if((j>>k)&1){a=a+t[k];h=k;}
            if(mod(a,2)==V{}){
                for(int& v:a)v/=2;
                t[h]=a;
                change=true;
                break;
            }
        }
        if(!change)return t;
    }
}
Rows const& sat(int mask){
    static map<int,Rows> table;
    auto it=table.find(mask);
    if(it==table.end())it=table.emplace(mask,saturate(mask)).first;
    return it->second;
}
int mode(int j){return j>=6?j-4:j;}
bool fixed_test(V b,F x,int q){
    int pos=1, minus=0;
    for(int j=1;j<8;j++){
        int r=4*x[mode(j)-1];
        if(r==q)pos|=1<<j;
        if(2*r==-q)minus|=1<<j;
    }
    for(V a:sat(pos))if(rem(dot(a,b),q))return false;
    for(V a:sat(minus))if(rem(dot(a,b),q/2))return false;
    return true;
}

// Conditions on the five second-rotation harmonics with an affine term.
Tri<6> rotation_equations(H const& t,V c,int q){
    Tri<6> m(4*q);
    int Q=q/4;
    for(V a:t){
        V u=trn(a,fo),v=mul(a,a,2*q);
        for(int i=0;i<8;i++){
            array<int,6> row{};
            row[5]=Q*trace(u);
            for(int j=0;j<8;j++){
                int h=plusg(i,neg(j));
                for(int k=1;k<=5;k++)row[k-1]+=hc(k,j)*u[h];
                row[5]-=2*c[j]*v[h];
            }
            m.put(row);
        }
    }
    for(int i=0;i<8;i++){
        array<int,6> row{};
        row[5]=q*Q;
        for(int j=1;j<=5;j++)row[j-1]=q*hc(j,i);
        m.put(row);
    }
    return m;
}
template<class Fn>void rotations(Tri<6>const& m,F x,int q,Fn call){
    int Q=q/4;
    if(m.rows[5][5]<m.m)return;
    F y{};
    auto walk=[&](auto&& next,int j)->void{
        if(j<0){
            if(arch(x,y,Q))call(y);
            return;
        }
        auto& a=m.rows[j];
        int p=a[j],v=-a[5];
        for(int k=j+1;k<5;k++)v-=a[k]*y[k];
        if(v%p)return;
        int lo=max(2*x[j],-4*x[j])-Q;
        int step=m.m/p;
        for(int b=lo+rem(v/p-lo,step);b<=Q;b+=step){
            y[j]=b;
            next(next,j-1);
        }
    };
    walk(walk,4);
}

// Whether the quadratic trace can be nonzero mod 16q on the difference
// lattice, allowing each element of t/b as possible reciprocal of beta.
// Here t is generated by the ratios of translates of b without c.
bool norm_possible(Rows const& l,H const& t,V b,int q){
    int m=16*q;
    V iv=inverse(b,m);
    H u;
    for(int k=0;k<8;k++)u[k]=gram(mul(t[k],iv,m));
    for(size_t i=0;i<l.size();i++)for(size_t j=i;j<l.size();j++){
        V z=mul(l[i],l[j],m);
        for(V v:u)if(rem(dot(v,z),i==j?m:m/2))return true;
    }
    return false;
}
Rows delta_lattice(H const&r,int mask,int q){
    Tri<8> l(q);
    auto add=[&](V a){
        for(int i=0;i<8;i++)l.put(trn(a,i));
    };
    for(V b:sat(mask^255))for(V a:r)add(mul(a,b,q));
    Rows const& basis=sat(mask);
    int k=int(basis.size());
    Tri<8> eq(q);
    for(V a:l.rows){
        V z{};
        for(int i=0;i<k;i++)z[i]=rem(pairtr(a,basis[i]),q);
        eq.put(z);
    }
    H x{};
    for(int j=k-1;j>=0;j--){
        auto& row=eq.rows[j];
        int p=row[j];
        for(int i=j+1;i<k;i++){
            ll u=-dot(row,x[i]);
            assert(u%p==0);
            x[i][j]=rem(u/p,q);
        }
        x[j][j]=q/p;
    }
    Rows out;
    for(int i=0;i<k;i++){
        V a{};
        for(int j=0;j<k;j++)a=a+x[i][j]*basis[j];
        a=mod(a,q);
        for(V u:l.rows)assert(rem(pairtr(u,a),q)==0);
        out.push_back(a);
    }
    return out;
}
// The smaller order t contains b/beta. Products with fixed modes use
// the larger order r, including the restrictions furnished by c.
bool delta(H const&t,H const&r,V b,F y,int q){
    int mask=0;
    for(int j=1;j<8;j++)if(4*y[mode(j)-1]!=q)mask|=1<<j;
    Rows l=delta_lattice(r,mask,q);
    for(V v:l)if(mod(v,8)!=V{})return true;
    return norm_possible(l,t,b,q);
}
bool local_parity(V c,V b,F x,int q){
 int m=2*q,mask=1;
 for(int j=1;j<8;j++)if(4*x[mode(j)-1]==q)mask|=1<<j;
 for(V a:sat(mask)){
    for(int h=0;h<8;h++){
        V t;
        for(int i=0;i<8;i++)t[i]=rem(c[plusg(i,h)]*inv(c[i],m),m);
        for(int i=0;i<8;i++){
           ll zz=0;
           for(int j=0;j<8;j++){
               int l=plusg(i,neg(j)),r=t[j];
               zz+=ll(a[j])*r*(b[l]-r*c[l]);
           }
           if(rem(zz,m))return false;
        }
    }
 }
 return true;
}

struct Stats{
    ll fixed=0,rot=0,parity=0,bound=0;
    set<pair<F,F>> spectra;
};
void verify(int e,Reps const& weights,Weyl const& w){
    int q=1<<e;
    Stats st;
    for(auto const& entry:weights){
        V b=entry.second,iv=inverse(b,q);
        Form f(b,q);
        Tri<8> t(q);add_ratios(t,b,iv);
        if(!close_ring(t,f))continue;
        for(auto const& group:w){
            H const& gc=group.first;
            bool ok=true;
            for(V x:t.rows){
                for(V y:gc)if(rem(pairtr(x,y),q)){ok=false;break;}
                if(!ok)break;
            }
            if(!ok)continue;
            Tri<8> r=t;add_ratios(r,group.second[0].c,iv);
            if(!close_ring(r,f))continue;
            for(auto const& u:group.second){
                V c=u.c;
                F x=u.x;
                if(!fixed_test(b,x,q))continue;
                st.fixed++;
                auto m=rotation_equations(r.rows,c,q);
                rotations(m,x,q,[&](F y){
                    st.rot++;
                    V z=unpack(y,q/4);
                    assert(mod(z,4)==V{});
                    for(int&i:z)i/=2;
                    if(!local_parity(c,z,x,q))return;
                    st.parity++;
                    if(!delta(t.rows,r.rows,b,y,q))return;
                    st.bound++;
                    st.spectra.emplace(x,y);
                });
            }
        }
    }
    cout<<"row "<<d<<" "<<e<<" "<<weights.size()<<" "<<st.fixed<<" "<<st.rot
        <<" "<<st.parity
        <<" "<<st.bound<<" "<<st.spectra.size()<<endl;
    for(auto const& [x,y]:st.spectra){
        cout<<"test "<<d<<" "<<e;
        for(int i:x)cout<<" "<<i;
        for(int i:y)cout<<" "<<i;
        cout<<"\n";
    }
    cout<<flush;
}
int main(){
    for(int expected:{21,33}){
        vector<pair<V,int>> c;Rows u;
        read_field(expected,c,u);
        proper_blocks();
        auto p=weights(c,u);
        for(int e=2;e<=7;e++){
            if(e>=4&&p[e].empty())continue;
            auto w=weyl(1<<e);
            if(e<4)assert(w.empty());
            else verify(e,p[e],w);
        }
    }
    cout<<"done"<<endl;
}
