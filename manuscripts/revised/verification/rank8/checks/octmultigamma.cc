// C++17. Run next to octmultispectral.txt with assertions enabled.
#define OCTMULTICROSS_INCLUDE
#include "octmulticross.cc"
namespace gamma120 {
using namespace cross120;
void divides(const SetU& H,int i,int d,int k=-1){
    VecU x{};x[i]=RU/d;
    if(k>=0)x[k]=-RU/d;
    for(int j=0;j<18;j++){
        int a=rem2(x[j],RU);
        assert(a%H[j][j]==0);
        for(int l=j;l<18;l++)
            x[l]=rem2(ll(x[l])-ll(a/H[j][j])*H[j][l],RU);
    }
}
void active(Basis W){
    F u{};u[2]=u[7]=1;
    UC T(W,u);
    auto zero=[&](int i){VecU x{};x[i]=1;T.raw.push_back(x);};
    zero(1);zero(16);
    for(int l:{3,5,6}){zero(9+l);zero(2+l);}
    auto H=echelon(T.raw,RU);
    divides(H,6,16);
    divides(H,4,32);
    divides(H,9,64);
    divides(H,3,128,9);
    divides(H,0,128);
    divides(H,10,64);
}
set<A> before,after;
bool passes(A v){
    if(v[6]==64&&(v[4]+v[5])%64)return false;
    int t=(64+v[6]+2*v[1])/4;
    return 64*(t+v[3])-2*v[3]*v[3]>=256;
}
void solve(int id,Basis W){
    if(id<1100||id>1160)return;
    active(W);
    spec120::Search s;s.go(id,W);
    for(auto v:s.records){
        if(v[8]!=8||v[13]!=8||v[9]||v[11]||!passes(v))continue;
        auto check=[&](const Z& z){
            if(z[X120]||(z[V]==64&&z[Y8]))return;
            assert(id!=1120);
            F b{};b[0]=64;
            for(int i=0;i<7;i++)b[mode[i]]=z[old[i]]*(i<6?2:1);
            for(auto t:eval(b))assert(t.div(4));
            before.insert(v);
            if(v[4]==128){assert(v[0]==-32);return;}
            after.insert(v);
            assert(!v[4]&&v[6]==64);
            assert(v[5]==64||v[5]==128);
            for(int i:{X12,Y12,Y120})assert(z[i]%32==0);
        };
        s.lifts.run(v);visit(s.lifts,16,check);
    }
}
void run(){
    spec120::load();spec120::foreach(solve);
    cout<<"projected tuples "<<before.size()<<" -> "<<after.size()<<endl;
    for(auto v:after){for(int i=0;i<7;i++)cout<<v[i]<<" ";cout<<endl;}
}
}
#ifndef OCTMULTIGAMMA_INCLUDE
int main(){gamma120::run();}
#endif
