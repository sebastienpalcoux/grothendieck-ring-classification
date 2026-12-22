// Full signed orbit of eight in the sixth profile at 24,120.
// Run with the j=2 records of octmultisparse.cc.
#define OCTMULTIWAVEROWS_INCLUDE
#include "octmultiwaverows.cc"

namespace wave_full {
using namespace wave_rows;
using namespace six120;
using four120::Space;
using Weight=array<int,4>;

// In A the four positions have translates numbered by 0,1,2,3.
// The local ratios at the induction labels restrict the possible weights.
vector<Weight> weights(Mat I,Mat L){
    Ratios d(I,2),a(L,6);
    Weighted G;
    for(int h=1;h<8;h++)for(int g:{0,4}){
        array<Z,4> x{},y{};
        for(int j=0;j<4;j++){
            x[j]=d.get(g^j,h);y[j]=a.get(g^j,h);
        }
        for(int t=0;t<2;t++){
            Z z=x[0]*4;
            for(auto v:x)z=z-v;
            if(!G.add(z,y,2-t))return {};
            for(auto&v:x)v=v*v;
            for(auto&v:y)v=v*v;
        }
    }
    vector<Weight> w;
    for(int i=-3;i<=3;i++)for(int j=-3;j<=3;j++)for(int k=-3;k<=3;k++){
        int u=-i-j-k;
        if(u*u+i*i+j*j+k*k>12)continue;
        bool ok=true;
        for(auto&r:G.G.A)if((r[0]*i+r[1]*j+r[2]*k+r[3])%32)ok=false;
        if(ok)w.push_back({u,i,j,k});
    }
    return w;
}

// Write beta=rho^2 b and alpha=2 rho^2 a, using units modulo 16.
// Slice gives projective representatives. Targets restores every relative odd scalar.
struct Units {
    vector<F> b,a;
    explicit Units(Basis W){
        for(F&r:W)r=2*r;
        Slice B(strip(kernel(W,255),2),2);
        B.each([&](F z){
            z=residue(z,16);
            if(wave120::colour(z).signature==0)b.push_back(z);
            return false;
        });
        // Intersect the trace-zero section divided by rho^2 with 2 O
        // and divide by 2. Each cut divides by rho, so correct by rho^4/2.
        auto k=strip(kernel(W,254),2);
        for(int h=0;h<4;h++)cut(k);
        F r=prod(rho,rho),u=half(prod(r,r));
        for(F&z:k)z=times2(z,u,six120::P);
        Slice A(k,2);
        A.each([&](F z){
            z=residue(z,16);
            int s=wave120::colour(z).signature;
            if(s>0&&s!=5)a.push_back(z);
            return false;
        });
    }
};
// The two rows of f=p_Z/c_Z, on induction and on the orbit.
// All ratios are computed modulo 16, with one more bit for squares.
struct Rat {
    Basis p;
    Rat(Mat c,bool induction){
        for(int g=0;g<8;g++){
            F x=Space::cv(induction?c[g]:c[g].divide(1));
            x=divide(divide(x));assert(res(x)==1);
            F a=half(prod(act(g,rho),invrho));
            p[g]=times2(times2(a,a,16),power(residue(x,16),95,16),16);
        }
    }
    void get(F z,Basis&f,Basis&sq)const{
        for(int g=0;g<8;g++){
            f[g]=times2(p[g],act(g,z),16);
            sq[g]=times2(f[g],f[g],32);
        }
    }
};
using Code=array<F,4>;
// First use the entries of V diag(f) V on two induction positions.
Code key(const Basis&f,const Basis&sq,bool ind){
    Code c;
    for(int j=0;j<4;j++){
        auto&v=j<2?f:sq;
        int g=4*(j%2);
        F a=v[g]+v[g+1]+v[g+2]+v[g+3];
        c[j]=residue(ind?8*v[g]-a:a,j<2?16:32);
    }
    return c;
}
struct Targets {
    map<Code,set<Code>> book;
    Targets(const Units&u,Mat m){
        Rat v(m,true);
        Basis f,sq;
        for(auto z:u.b){
            v.get(z,f,sq);
            Code t;
            for(int j=0;j<4;j++){
                auto&x=j<2?f:sq;
                int g=4*(j%2);
                t[j]=residue(x[g+1]+x[g+2]+x[g+3]-3*x[g],j<2?16:32);
            }
            auto c=key(f,sq,true);
            for(int k=1;k<16;k+=2){
                Code ck{},tk{};
                for(int j=0;j<4;j++){
                   int m=j<2?16:32,d=j<2?k:k*k;
                   ck[j]=residue(d*c[j],m);tk[j]=residue(d*t[j],m);
                }
                book[ck].insert(tk);
            }
        }
    }
    bool accepts(const Units&u,Mat m,const vector<Weight>&ws)const{
        Rat v(m,false);
        Basis f,sq;
        for(auto z:u.a){
            v.get(z,f,sq);
            auto it=book.find(key(f,sq,false));
            if(it==book.end())continue;
            for(auto&w:ws)for(auto&t:it->second){
                bool ok=true;
                for(int j=0;j<4&&ok;j++){
                    auto&x=j<2?f:sq;
                    int g=4*(j%2);
                    for(int k=0;k<8;k++){
                        int a=0;
                        for(int i=0;i<4;i++)a+=w[i]*x[g+i][k];
                        if((a-t[j][k])%(j<2?16:32)){ok=false;break;}
                    }
                }
                if(ok)return true;
            }
        }
        return false;
    }
};
using Index=pair<Basis,Tuple>;
struct Full:Survey{
    map<Basis,Units> u;
    set<pair<Index,Tuple>> tried;
    map<Index,Targets> tg;
    int tested=0,count=0;
    set<int> ids;
    set<Basis> E;
    virtual void rest(const Assignment&,const List&){}
    void end(const Assignment&s,const List&v)override{
        if(!s.u[off+X12+2]){
            ids.insert(s.id);E.insert(s.E);++count;
            rest(s,v);return;
        }
        ++tested;
        assert((peak120::key(s.u)==peak120::Profile{8,0,4,-8,16}));
        Tuple x{};
        for(int j=0;j<6;j++)x[j]=s.u[off+X12+j];
        Index idx{s.E,x};
        auto&unit=u.try_emplace(s.E,s.E).first->second;
        Mat i=Match::vacuum(s);
        auto&T=tg.try_emplace(idx,unit,i).first->second;
        for(auto&r:v){
            assert(r.first==6&&r.b==Tuple{});
            if(!tried.emplace(idx,r.a).second)continue;
            auto a=encode(s.S,r.a);
            auto w=weights(i,a);
            assert(!T.accepts(unit,a,w));
        }
    }
    void last(){
        cout<<"Full "<<tested<<" "<<u.size()<<" "<<tg.size()<<" "<<tried.size()<<endl;
        cout<<"Pairs "<<count<<" "<<ids.size()<<" "<<E.size()<<endl;
    }
};
}
#ifndef OCTMULTIWAVEFULL_INCLUDE
int main(int n,char**c){
    assert(n==2);ifstream in(c[1]);assert(in);
    wave_full::Full v;peak120::run(in,v);v.totals();v.last();
}
#endif
