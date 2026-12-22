// The last valuation-six order at conductor 60. All lattices are local at two.
#define OCT60_GAIN_EXTRA
#include "oct60gain.cc"

namespace sixend {
using gain::rho;
using gain::div;
using gain::plus;
vector<F> factors[2];

void target(const Basis& A,int code){
    // q is a unit of residue one. Tr(O) = 2 Z_2.
    F q=gain::at_one(U.at(code));
    int n=0;
    for(F a:lifts[1])for(F b:lifts[2]){
        F t=q*a*b;
        if(!test(A,t,16))continue;
        assert(!div(plus(t-rho(t)),8));
        n++;
    }
    assert(n==32);
}

void check(const Basis& A,bool anti,int k,int N){
    // Relative trace zero, or the smaller tau-negative lattice.
    vector<F> W=anti?vector<F>{x,mon(3),mon(5),mon(7)}:gain::reltrace();
    gain::restrict_to(W,A,64);
    int v=k/2,e=k%2,r=anti?8:4;
    Basis L[6];
    for(int i=1;i<=N;i++){
        auto B=W;
        for(int j=0;j<8;j++)B.push_back(mon(j,1<<(v+i)));
        L[i]=hnf(B);
    }
    int counts[6]={};
    auto digit=[&](auto& self,int n,F w)->void{
        if(!contains(L[n],w))return;
        if((1<<(n+v))>=r && div(plus(w),r))return;
        counts[n]++;
        if(n<N)for(auto&u:lifts[n])self(self,n+1,w*u);
    };
    for(F a:factors[e])for(int l=0;l<15;l++,a=a*generator)
        digit(digit,1,(1<<v)*(e?a*pi:a));
    cout<<anti<<" "<<k;
    for(int j=1;j<=N;j++)cout<<" "<<counts[j];
    cout<<endl;
    assert(counts[N]==0);
}
}
int main(){
    for(int i=0;i<7;i++)for(int&v:fu[i])cin>>v;
    for(int i=0;i<10;i++){int j;cin>>j;for(int&v:U[j])cin>>v;}
    setup();
    for(int e=0;e<2;e++)for(int i=0;i<100;i++){
        F a;for(int& t:a)cin>>t;
        sixend::factors[e].push_back(a);
    }
    assert(cin);
    solve(1201,0,1);solve(1224,0,1);
    int n=0;
    for(auto& [A,S]:orders)if(index2(A)==20){
        assert((S==set<int>{1201,1224}));
        if(n++!=4)continue;
        const Basis last={one,F{0,1,0,3,0,11,0,2},F{0,0,1,2,10,5,25,30},
          F{0,0,0,4,0,10,0,28},F{0,0,0,0,16,0,16,16},mon(5,16),mon(6,32),mon(7,32)};
        assert(A==last && gain::sum_order(A)==A);
        for(int code:S)sixend::target(A,code);
        for(int k=0;k<4;k++)sixend::check(A,false,k,k?3:5);
        for(int k=0;k<6;k+=2)sixend::check(A,true,k,3);
    }
    assert(n==8);
}
