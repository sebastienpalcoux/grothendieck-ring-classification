// Equality in a two-column Gram bound, for the three further pairs.
// C++17 with assertions. Arguments are the projection catalog,
// the file of octmultipairregular, and two output files.
#define OCTMULTIPAIRSIEVE_INCLUDE
#include "octmultipairsieve.cc"

namespace saturate120 {
using namespace pairsieve120;
using mirror120::indexof;
using Row=System::Row;
using Table=array<int,6>;
struct Gram{
    int xx,xz,xu,zz,zu,uu;
    void impose(System&B,int k)const{
        auto add=[&](int i,int j,int a,int b,int c){
            if(!a){B.vanish(i);return;}
            if(!b){B.vanish(j);return;}
            if(ll(a)*b==ll(c)*c){
                int d=gcd(a,abs(c));
                Row r{};r[i]=U(c/d);r[j]=U(-a/d);B.T.add(r);
            }
        };
        add(k,k+7,xx,zz,xz);
        add(k,k+14,xx,uu,xu);
        add(k+7,k+14,zz,uu,zu);
    }
};
using Matrix=array<Gram,7>;
Matrix matrix(const LowRecord&r,const Signed&a){
    Matrix z{};
    constexpr int p[]={12,13,3,5,4,6};
    for(int d=0;d<6;d++){
        assert(!(r.p[p[d]]%2048));
        int x=a.xy[d],y=a.xy[d+6],b=r.p[p[d]]/2048,t=32-b;
        z[d]={8*(32*t-x*x),-16*x*y,32*b*x,
              32*(32*b-y*y),-64*t*y,128*t*b};
    }
    assert(!(r.p[9]%4096)&&!(r.p[8]%2048));
    int v=r.p[9]/2048,t=(32+v)/2,x=r.p[8]/2048;
    z[6]={4*32*(t+x)-8*x*x,8*x*(32-v),0,8*(1024-v*v),0,0};
    return z;
}
struct Grid{
    int i,j,k,l;
    System B;
    Grid(int h,const LowRecord&r,const Basis&O,const Basis&E){
        tie(i,j)=labels(h);k=indexof(i);l=indexof(j);
        B.parity(O,E);B.known(r.p);
    }
    System system(const Matrix&G)const{
        auto A=B;
        for(int d=0;d<7;d++)G[d].impose(A,d);
        return A;
    }
    int check(const Matrix&G)const{
        auto A=system(G);
        auto implied=[&](int i,int j,int f,int m){
            Row r{};r[14+i]=System::m/m;r[14+j]=U(f*(System::m/m));
            auto T=A.T;return !T.add(r);
        };
        if(implied(k,l,1,128)&&implied(k,l,-1,128))return 0;
        if(implied(k,l,0,64)||implied(l,k,0,64))return 1;
        return 2;
    }
};
void run(const char*prefix,const char*src,const char*dst,const char*bits){
    pairsieve120::init();
    auto L=catalog(prefix);auto O=basefour::orders(5,0);
    ifstream f(src,ios::binary);
    ofstream g(dst,ios::binary),w(bits,ios::binary);
    assert(f&&g&&w);
    map<pair<int,int>,Grid>T;
    map<int,array<int,3>> count;
    set<int>P,I;set<Basis>E;
    Signed a;Clip c;int all=0,n=0;
    while(a.read(f)){
        ++all;
        auto&r=L.at(a.pos-1);int h=pairmask(r);assert(h==3||h==9||h==10);
        int b=c.tighten(r,a,other_label(h));
        auto&p=T.try_emplace(make_pair(a.pos,b),h,r,O.at(r.id),c.E[b]).first->second;
        int k=p.check(matrix(r,a));
        ++count[h][k];
        if(!k)continue;
        ++n;P.insert(a.pos);I.insert(r.id);E.insert(r.E);
        a.write(g);w.put(char(k));
    }
    g.close();w.close();assert(f.eof()&&g&&w&&all==147296);
    for(auto&[h,v]:count)cout<<"Pair "<<h<<" "<<v[0]<<" "<<v[1]<<" "<<v[2]<<endl;
    cout<<"Gram "<<T.size()<<" "<<c.E.size()<<" "<<n<<" "
        <<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRSATURATE_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    saturate120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
