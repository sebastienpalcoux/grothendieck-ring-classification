// Signatures on the two groups of four. C++17 with assertions.
// Arguments are the projection list, base stream and joint records and flags.
#define OCTMULTITWINS_INCLUDE
#include "octmultitwins.cc"
namespace fouravoid120 {
using namespace twins120;
using twins120::Source;using twins120::Low;using twins120::XList;
using twins120::Traits;using twins120::Unit;
using namespace six120;
// At three use the cubed residue up to rational units and translation.
static int ternary(F z){
    int t=65536;
    for(int g=0;g<8;g++){
        int n=0;
        for(int x:normalodd(act(g,z),3))n=3*n+x;
        t=min(t,n);
    }
    assert(0<t&&t<65536);return t;
}
static void avoid(const Unit&v,bool vacuum){
    // Check the residues with the power of two absorbed into the scalar.
    F z=times2(component(v.n,0),v.z,16);
    assert(residue(z,2)==::one);
    auto p=second120::profile(z,0,vacuum);assert(p);
    int m=p->first;assert(m==v.type);
    if(vacuum)assert(m==0&&ternary(p->second)==81);
    else assert((m&1)||ternary(p->second)!=81);
    if(m&2)return;
    auto&t=six120::C.masks[m];
    F iz=normal(mul(z,t.inv,16),16);
    auto&u=six120::C.H.at(pack4(iz));assert(u.size()==1);
    F h=normalodd(prod(u.front().second,t.b),5);
    F b=mododd(radical(h),5);
    for(int i=0;i<8;i++)assert((b[i]!=0)==(i==(vacuum?6:4)));
}
static void global(Banks&B,int l){
    set<int> target;
    for(auto&v:B.get(0,0)){
        target.insert(gcd(2*v.j[4],32));
        if(l==3)avoid(v,true);
    }
    int m=l==3?60:102;
    set<array<int,3>> rows;
    for(auto&v:B.get(m,8)){
        if(v.c!=(l==3?1:4))continue;
        assert(v.k>0);
        if(l==3&&v.k==4)avoid(v,false);
        rows.insert({v.k,v.leading,gcd(v.j[4],32)});
    }
    set<pair<int,int>> pairs;
    for(auto [i,u,x]:rows)for(auto [j,v,y]:rows){
        if(i>j||(!u&&!v))continue;
        if((i==2)!=(j==2))continue;
        bool ok=false;
        for(int a=1;a<32;a+=2)if(target.count(gcd(x+a*y,32)))ok=true;
        if(ok)pairs.emplace(i,j);
    }
    cout<<"Branch "<<l;
    for(auto[i,j]:pairs)cout<<" "<<i<<j;
    cout<<endl;
    for(auto[i,j]:pairs){
        if(l==3)assert((i==4||i==5)&&j==5);
        else assert((i==1||i==5)&&j==6);
    }
}
void run(const char*prefix,const char*base,const char*records,const char*flags){
    Source A(prefix,base);
    ifstream f(records,ios::binary),bits(flags,ios::binary);assert(f&&bits);
    A.A.clear();Signed s;while(s.read(f))A.A.push_back(s);
    assert(f.eof()&&A.A.size()==13724);
    map<int,Banks>B;set<pair<int,int>>seen;
    int n=0,used=0;
    for(int j=0;j<int(A.A.size());j++){
        int flag=bits.get();assert(0<flag&&flag<=32);
        if(!(flag&16))continue;
        auto&a=A.A[j];auto&r=A.L[a.pos-1];auto b=mass(r);
        assert((b[4]==16)!=(b[3]==16));
        int l=b[4]==16?3:6;
        int e=A.index(j,3);assert(e>=0);
        auto&bank=B.try_emplace(e,A.R.E[e]).first->second;
        if(seen.emplace(l,e).second)global(bank,l);
        if(l!=3)continue;
        n++;
        auto u=A.system(e,j);Traits t(r,a,3);t.tighten(u);
        XList X(t,2);X.begin(u,60,4);
        for(auto&d:X.rows){
            if(d.t[2]!=2||d.t[3]||d.t[4]||d.t[5]||d.n!=8)continue;
            if(color(four120::Space::cv(four120::Pair::shrink(local_row(d.x)[0],8)))!=1)continue;
            assert(d.x[2]==0);used++;
        }
    }
    assert(bits.get()==EOF);
    cout<<"Checked "<<B.size()<<" "<<seen.size()<<" "<<n<<" "<<used<<endl;
}
}
#ifndef OCTMULTIFOURAVOID_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);fouravoid120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
