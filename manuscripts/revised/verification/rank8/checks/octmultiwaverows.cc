// The two common columns at 24,120. Read the j=2 projection of
// octmultisparse.cc as in octmultiwavepeak.cc. C++17 with assertions.
#define OCTMULTIWAVEPEAK_INCLUDE
#include "octmultiwavepeak.cc"

namespace wave_rows {
using namespace low120;
using peak120::Profile;
using four120::PS;
using four120::root;
using Tuple=array<int,7>;
using Rows=vector<Tuple>;
using Equation=RowU<21>;
constexpr int M=1<<18,q=32;
constexpr int i=4,k=5; // 24,120 in the order 12,60,8,40,24,120,5

// Put u_24,u_120 last so they are assigned first.
// The first 12 places contain the other five u's and the seven z's.
int u(int j){return j==i?20:j==k?19:j==6?4:j;}
int delta(int j){return j==2||j==3?1:-1;}
Tri<21> common(const Basis& W){
    static const auto maps=lens::highmaps();
    Tri<21> G(M);
    for(int t=0;t<5;t++)for(auto a:D0){
        Equation r{};
        for(int j=0;j<7;j++){
            U x=a[j]*(M/8);
            if(t==0)r[12+j]+=x;
            if(t==1)r[5+j]+=x;
            if(t==2&&j<2)r[u(j)]+=x;
            if(t>=3&&2<=j&&j<6)r[u(j)]+=t==4?-delta(j)*x:x;
        }
        G.add(r);
    }
    // The translated rotation congruences through 32.
    for(auto z:W)for(int g=0;g<8;g++){
        F b=act(g,z),A[6][2]{};
        for(int t=0;t<=5;t++){
            for(int h=0;h<2;h++){
                F v{};
                for(int j=0;j<8;j++)v=v+b[j]*maps[h][j];
                A[t][h]=residue(v,8192);
            }
            b=act(5,times2(b,b,8192));
        }
        for(int t=0;t<=5;t++)for(int h=0;h<2;h++){
            U f=M/(8*q*(1<<t));
            for(int a=0;a<(1<<max(t-1,0));a++){
                Equation r{};
                for(int j=0;j<7;j++){
                    r[12+j]=(t?-f:f)*A[t][h][j];
                    if(t)r[5+j]=(t==1||(a&1)?f:-f)*A[t-1][h][j];
                    if(t>=2&&(a&1)&&j<2)
                        r[u(j)]=2*f*A[t-2][h][j]*(t==2||(a&2)?1:-1);
                    if(t>=3&&(a&1)&&2<=j&&j<6)
                        r[u(j)]=4*f*A[t-3][h][j]*(t==3||(a&4)?1:-1)*
                                ((a&2)?-delta(j):1);
                }
                G.add(r);
            }
        }
    }
    G.reduce();
    return G;
}
struct Bounds {
    Tuple limit{};
    int X[2]{};
    Bounds(const Spec& a,Tri<21>& G){
        auto force=[&](int l,int h=-1,int b=0){
            Equation r{};r[l]=1;if(h>=0)r[h]=b;G.add(r);
        };
        auto get=[&](int l){assert(a[off+l]%(D/q)==0);return a[off+l]/(D/q);};
        for(int j=0;j<6;j++){
            int m=get(A12+2*j),n=get(A12+2*j+1);
            int x=get(X12+j),y=get(Y12+j);
            assert(m+n==q);
            limit[j]=8*(q*m-x*x);
            if(j>=i)X[j-i]=x;
            if(m&&m==abs(x))force(u(j),12+j,-4*signum(x));
            if(n&&n==abs(y))force(u(j),5+j,2*signum(y));
            if(!m||!n)force(u(j));
            if(q*n==y*y)force(5+j);
        }
        int r=get(X5);
        assert(get(T)==q&&get(Y5)==q);
        limit[6]=4*q*(q+r)-8*r*r;
        force(u(6));force(11);
        for(int j=0;j<7;j++)if(!limit[j])force(12+j);
    }
};
int support(const Tuple& x){
    int b=(1<<i)|(1<<k);
    for(int j=0;j<7;j++)if(x[j])b|=1<<j;
    return b;
}
Mat encode(Stable& S,const Tuple& x){
    Stable::Poly p{};
    copy(x.begin(),x.end(),p[0].begin());
    return S.encode(p);
}
struct Candidates {
    const Assignment& s;
    Tri<21> G;
    Bounds B;
    Rows rows;
    Tuple x{};
    int calls=0;
    Candidates(const Assignment& s,const Tri<21>& C):s(s),G(C),B(s.u,G){
        // On the x coordinates add the closed linear tests before
        // elimination. The factor 512 includes the encoding divisor.
        for(auto& r:s.M.R){
            Equation v[4]{};
            for(int j=0;j<7;j++){
                Z h{};
                for(int g=0;g<8;g++){
                    Z w{};
                    for(int l=0;l<4;l++)w=w+root[l]*D0[(g&4)+l][j];
                    h=h+w.shift(g)*(root[0]-root[2])*s.S.q0[g]*s.M.at(r,g);
                }
                U f=M/(512*q);
                v[0][12+j]=h.a*f;v[1][12+j]=h.b*f;
                v[2][12+j]=h.c*f;v[3][12+j]=h.d*f;
            }
            for(auto w:v)G.add(w);
        }
        G.reduce();
        for(int j=19;j<=20;j++)if((64*(G.A[j][19]+G.A[j][20]))%(unsigned)M)return;
        rec(6,(1<<i)|(1<<k));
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
        const auto& r=G.A[12+j];
        U y=-64*(r[19]+r[20]);
        for(int h=j+1;h<7;h++)y-=r[12+h]*x[h];
        U d=r[12+j];if(y&(d-1))return;
        int step=M/d,z=(y&(M-1))/d;
        if(!z){x[j]=0;rec(j-1,mask);}
        int m=mask|(1<<j),w=PS::size(m);
        for(int h=j+1;h<7;h++)if(w*x[h]*x[h]>B.limit[h])return;
        int hi=isqrt(B.limit[j]/w),lo=PS::size(mask)<w?1:-hi;
        for(int t=lo+rem2(z-lo,step);t<=hi;t+=step)if(t){
            x[j]=t;rec(j-1,m);
        }
    }
};
struct Ratios {
    Mat a{},b{};
    Ratios(Mat v,int n){
        for(int h=0;h<8;h++){
            Z z=v[h].divide(n/4);
            for(int j=0;j<n%4;j++)z=(z*Z{1,1,1,1}).divide(1);
            a[h]=z;b[h]=z.inv();
        }
    }
    Z get(int g,int h)const{return a[g^h]*b[g];}
};
struct Orbit {
    Tuple x;
    Mat c;
    int mask,size,n,mate=0;
    Ratios L;
    Orbit(const Assignment&s,const Tuple& x):
      x(x),c(encode(s.S,x)),mask(support(x)),size(PS::size(mask)),
      n(PS::sval(c[0])),L(c,n){
        if(size==4){
            for(int g=1;g<4&&!mate;g++)
                for(int j=0;j<7;j++)
                    if((mask>>j&1)&&sign(label[j]^3,g)<0)mate=g;
            assert(mate);
        }
    }
};
struct Weighted {
    Tri<4> G{32};
    bool add(Z y,const array<Z,4>& v,U scale){
        Z a=(v[1]-v[0])*scale,b=(v[2]-v[0])*scale,c=(v[3]-v[0])*scale;
        y=y*scale;
        G.add({a.a,b.a,c.a,y.a});
        G.add({a.b,b.b,c.b,y.b});
        G.add({a.c,b.c,c.c,y.c});
        G.add({a.d,b.d,c.d,y.d});
        return G.A[3][3]==32;
    }
    bool good()const{
        for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++){
            int t=x+y+z;
            if(x*x+y*y+z*z+t*t>12)continue;
            bool ok=true;
            for(auto& r:G.A)if((r[0]*x+r[1]*y+r[2]*z+r[3])%32)ok=false;
            if(ok)return true;
        }
        return false;
    }
};
struct Pair {
    Tuple a,b; // for a row orbit of eight, b is zero
    int first,second;
};
using List=vector<Pair>;
struct Match {
    const Candidates& D0c;
    Ratios I;
    List passed;
    int pairs=0;
    static Mat vacuum(const Assignment& s){
        Mat a=s.S.P[0].p;
        for(auto&z:a)z=z.divide(11);
        return a;
    }
    bool test(const Orbit& x,const Orbit& y)const{
        Weighted W;
        for(int h=1;h<8;h++)for(int g:{0,4}){
            array<Z,4> a{},b{};
            for(int j=0;j<4;j++)a[j]=I.get(g^j,h);
            if(x.size==8){
                for(int j=0;j<4;j++)b[j]=x.L.get(g^j,h);
            }else{
                b={x.L.get(g,h),x.L.get(g^x.mate,h),
                   y.L.get(g,h),y.L.get(g^y.mate,h)};
            }
            for(int j=0;j<2;j++){
                Z t=a[0]*4;
                for(auto z:a)t=t-z;
                Z r=t+a[0]*4;
                for(auto z:b)r=r-z;
                if(!r.div(16<<j)||!W.add(t,b,2-j))return false;
                for(Z& z:a)z=z*z;
                for(Z& z:b)z=z*z;
            }
        }
        return W.good();
    }
    int lower()const{
        auto p=peak120::key(D0c.s.u);
        if(p[3]==-8){
            if(p[2]==0)return p[0]==4?430:p[0]==6?560:530;
            return p[0]==2?580:p[0]==4?390:475;
        }
        return p[0]==8?600:p[2]==4?560:610;
    }
    void join(const Orbit& x,const Orbit& y){
        const auto&B=D0c.B;
        for(int j:{i,k})if(x.x[j]+y.x[j]!=2*B.X[j-i])return;
        for(int j=0;j<7;j++)if(4*(x.x[j]*x.x[j]+y.x[j]*y.x[j])>B.limit[j])return;
        // The separate bound at conductor eight for rows of unit dimension.
        int t=lower();
        ll z=4*((x.n==2?x.x[2]*x.x[2]:0)+(y.n==2?y.x[2]*y.x[2]:0));
        if((B.limit[2]-z)*4000000LL<=8192LL*9*t*t)return;
        ++pairs;
        if(!test(x,y))return;
        passed.push_back({x.x,x.size==8?Tuple{}:y.x,x.n,y.n});
    }
    explicit Match(const Candidates& C):D0c(C),I(vacuum(C.s),2){
        vector<Orbit> rows;
        map<pair<int,int>,vector<int>> bucket;
        const auto&B=C.B;
        for(auto& x:C.rows){
            int l=rows.size();rows.emplace_back(C.s,x);
            auto& t=rows.back();
            if(t.size==8){join(t,t);continue;}
            // Orbit size two has even multiplicity on the support.
            bucket[{x[i],x[k]}].push_back(l);
            auto a=bucket.find({2*B.X[0]-x[i],2*B.X[1]-x[k]});
            if(a!=bucket.end())for(int h:a->second)join(t,rows[h]);
        }
    }
};
// Summaries are cached only when all data of Match agree.
struct Key {
    Profile p;
    Tuple x;
    Rows rows;
    bool operator<(const Key& y)const{return tie(p,x,rows)<tie(y.p,y.x,y.rows);}
};
struct Signatures {
    map<pair<Basis,int>,int> cache;
    int get(const Basis&E,int mask){
        auto [it,b]=cache.try_emplace({E,mask},0);
        if(b){
            Basis W=E;for(auto&r:W)r=2*r;
            six120::Slice A(six120::strip(six120::kernel(W,mask),2),2);
            A.each([&](F f){
                auto c=wave120::colour(f);
                if(c.signature>0)it->second|=1<<c.signature;
                return false;
            });
        }
        return it->second;
    }
};
struct Survey:peak120::Peak {
    map<Basis,Tri<21>> common_rows;
    map<Key,List> saved;
    Signatures signs;
    map<Profile,array<ll,8>> counts;
    set<Basis> cells;
    set<int> indices;
    ll calls=0,rows=0,pairs=0,kept=0,maximum=0;
    virtual void end(const Assignment&,const List&){}
    void remaining(const Assignment& s)override{
        auto p=peak120::key(s.u);
        auto e=common_rows.find(s.b);
        if(e==common_rows.end())e=common_rows.emplace(s.b,common(s.b)).first;
        Candidates c(s,e->second);
        Key key{p,{},move(c.rows)};
        for(int j=0;j<6;j++)key.x[j]=s.u[off+X12+j];
        auto [it,newkey]=saved.try_emplace(key);
        auto& v=it->second;
        if(newkey){
            c.rows=move(key.rows);
            Match A(c);v=move(A.passed);
            calls+=c.calls;rows+=c.rows.size();pairs+=A.pairs;kept+=v.size();
            maximum=max(maximum,ll(A.pairs));
        }
        auto& r=counts[p];r[0]++;
        if(v.empty())return;
        ++r[1];
        List pass;
        int all=signs.get(s.E,254),odd=signs.get(s.E,170);
        bool sharp=p[0]!=4||p[1]!=8;
        int a=0,b=0;
        for(auto&t:v){
            int m=PS::size(support(t.a)),n=PS::size(support(t.b));
            if(t.first!=2||t.second!=2||m==2||(m==4&&n!=4)){
                assert(t.first==6&&t.second==6&&m==8);
                assert((p==Profile{8,0,4,-8,16}));
                ++r[7];pass.push_back(t);continue;
            }
            bool dyadic=(m==4&&t.a!=t.b&&(support(t.a)&~51)==0&&(support(t.b)&~51)==0);
            int mask=dyadic?odd:all;
            if(!mask)continue;
            ++a;
            if(sharp&&!(mask&~32))continue;
            if(!(m==4&&n==4&&!(support(t.a)&~51)&&!(support(t.b)&~51))){
                cerr<<"unexpected "<<s.id<<" "<<m<<" "<<n<<" "<<mask;
                for(auto a:t.a)cerr<<" "<<a;
                for(auto a:t.b)cerr<<" "<<a;
                cerr<<endl;
            }
            assert(m==4&&n==4&&!(support(t.a)&~51)&&!(support(t.b)&~51));
            assert(p[2]==0&&p[3]==-8);
            b|=m==8?1:t.a==t.b?2:4;
            pass.push_back(t);
        }
        if(a)++r[2];
        if(!pass.empty()){
            ++r[3];
            for(int h=0;h<3;h++)if(b>>h&1)++r[4+h];
            cells.insert(s.E);indices.insert(s.id);
            end(s,pass);
        }
    }
    void totals(){
        ll n=0;
        cout<<"Projected "<<saved.size()<<" "<<calls<<" "<<rows<<" "<<pairs<<" "<<kept<<" "<<maximum<<endl;
        for(auto& [p,r]:counts){
            cout<<"Support";for(int v:p)cout<<" "<<v;
            for(auto v:r)cout<<" "<<v;
            cout<<endl;n+=r[3];
        }
        cout<<"Left "<<n<<" "<<indices.size()<<" "<<cells.size()<<endl;
    }
};
}
#ifndef OCTMULTIWAVEROWS_INCLUDE
int main(int n,char**c){
    assert(n==2);ifstream in(c[1]);assert(in);
    wave_rows::Survey v;peak120::run(in,v);v.totals();
}
#endif
