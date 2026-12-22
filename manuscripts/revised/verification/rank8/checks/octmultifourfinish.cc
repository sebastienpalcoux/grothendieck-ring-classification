// The last profile with common support and four primitive modes.
// C++17 with assertions. Input split, seven-rows, four-groups and flags.
#define OCTMULTITWINS_INCLUDE
#include "octmultitwins.cc"
namespace fourfinish120 {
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
    assert(res(z)==1);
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

void run(const char*prefix,const char*base,const char*records,const char*flags){
    Source A(prefix,base);
    ifstream f(records,ios::binary),bits(flags,ios::binary);assert(f&&bits);
    A.A.clear();Signed s;while(s.read(f))A.A.push_back(s);
    assert(f.eof()&&A.A.size()==11648);
    map<int,Banks>B;
    set<array<int,3>>pairs;
    int n=0,used=0;
    for(int j=0;j<int(A.A.size());j++){
        int flag=bits.get();assert(flag==4||flag==32);
        if(flag==32)continue;
        auto&a=A.A[j];auto&r=A.L[a.pos-1];
        if(r.p[8]!=-6*2048||r.p[9]!=32*2048)continue;
        n++;int e=A.index(j,3);assert(e>=0);
        B.try_emplace(e,A.R.E[e]);
        auto u=A.system(e,j);Traits t(r,a,3);t.tighten(u);
        System::Row row{};row[16]=row[18]=u.m/128;u.T.add(row);
        XList X(t,2);X.begin(u,60,4);
        for(auto&v:X.rows){
           if(v.t[2]!=2||abs(v.t[4])!=2||v.n%4||v.x[2]||v.x[4])continue;
           int c=color(four120::Space::cv(four120::Pair::shrink(local_row(v.x)[0],v.n)));
           assert(v.n<=12&&(c==1||c==4));
           pairs.insert({e,v.n,c});used++;
        }
    }
    assert(bits.get()==EOF);
    int vacuum=0,other=0;
    for(auto&[e,K]:B)for(auto&v:K.get(0,0)){avoid(v,true);vacuum++;}
    for(auto [e,n,c]:pairs)for(auto&v:B.at(e).get(60,n))if(v.c==c&&v.k==4){
       avoid(v,false);other++;
    }
    cout<<"Contact "<<n<<" "<<used<<" "<<B.size()<<" "<<pairs.size()
        <<" "<<vacuum<<" "<<other<<endl;
}
}
#ifndef OCTMULTIFOURFINISH_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);fourfinish120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
