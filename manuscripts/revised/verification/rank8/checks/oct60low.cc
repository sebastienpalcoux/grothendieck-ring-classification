#define OCT60_EXTRA
#include "oct60base.cc"

namespace low {
constexpr int scale=64;
using Row=Vec<5>;
using Feature=array<Vec<6>,8>;
using Equations=Rows<12>;

// Four times the three isotypic projections on K^tau.
array<F,3> split(F a) {
    F b=expand(a,G[2]),c=expand(a,G[4]),d=expand(a,G[6]);
    return {a+b+c+d,2*(a-c),a+c-b-d};
}

// Coordinates in 1, (is-1)/2 over the unramified quartic.
// Evaluate 12 times the vacuum entry on a=b+sc.
Feature feature(F a) {
    F b=a;
    for(int j=1;j<8;j+=2)b[j]=0;
    auto u=split(3*b),v=split(s*(a-b));
    Feature z{};
    for(int i=0;i<4;i++){
        z[i]={u[1][2*i],u[2][2*i],v[0][2*i],v[1][2*i],v[2][2*i],u[0][2*i]};
        for(int j=2;j<5;j++)z[i+4][j]=rem(2*z[i][j]);
    }
    return z;
}
Equations equations(const Basis& H) {
    Equations a;
    for(F b:H){
       Feature u=feature(b),v=feature(expand(b*b,G[3]));
       for(int i=0;i<8;i++){
           Vec<12> t;
           copy_n(u[i].begin(),6,t.begin());
           copy_n(v[i].begin(),6,t.begin()+6);
           a.push_back(t);
       }
    }
    echelon(a,5,mod);
    return a;
}
// Left part (columns 0,...,5) or right part (columns 6,...,11).
int eval(const Vec<12>& a,const Row& x,int l) {
    int v=a[l+5]*scale;
    for(int i=0;i<5;i++)v+=x[i]*a[l+i];
    return v;
}
template<class Emit>
void enumerate(const Equations& a,const Row& lo,const Row& hi,
               const Row* first,Emit emit){
    const int m=(first?8:4)*scale;
    vector<int> b;
    for(const auto& t:a){
        int k=rem((first?eval(t,*first,6):0)-scale*t[5],m);
        if(b.size()>=5&&k)return;
        b.push_back(k);
    }
    Row x{};
    auto visit=[&](auto& self,int i)->void{
        if(i<0){emit(x);return;}
        int d=a[i][i],u=b[i];
        assert(d>0);
        for(int j=i+1;j<5;j++)u-=a[i][j]*x[j];
        u=rem(u,m);
        if(u%d)return;
        int step=max(1,m/d);
        for(x[i]=lo[i]+rem(u/d-lo[i],step);x[i]<=hi[i];x[i]+=step)self(self,i-1);
    };
    visit(visit,4);
}
bool vacuum(const Row& R,int h) {
    int u=scale+2*R[0]+R[1],v=R[2]+2*R[3]+R[4];
    int d=(8*scale)*(8*scale)>>(2+h/2);
    return rem(u*u+v*v,2*d)==d;
}
using Pattern=Vec<11>;
void rows(const Basis& H,int f,set<Pattern>& result,Vec<4>& count) {
    int h=index2(H);
    for(int i=0;i<8;i++)assert(contains(H,scale*mon(i)));
    auto a=equations(H);
    Row lo={-32,-32,-32,-32,-32}, hi={64,64,32,32,32};
    enumerate(a,lo,hi,nullptr,[&](const Row& R){
        count[0]++;
        if(!vacuum(R,h))return;
        count[1]++;
        assert(h!=24);
        if(R[1]==scale&&(f==2||R[0]==scale))return;
        Row l,t;
        for(int j=0;j<2;j++){
            l[j]=2*max(R[j],-2*R[j])-scale;
            t[j]=scale;
        }
        for(int j=2;j<5;j++){
            t[j]=scale-2*abs(R[j]);
            l[j]=-t[j];
        }
        enumerate(a,l,t,&R,[&](const Row& V){
            count[2]++;
            if(min({abs(V[2]),abs(V[3]),abs(V[4])})==scale)return;
            count[3]++;
            Pattern z{f,R[0],R[1],V[0],V[1]};
            for(int j=2;j<5;j++) {
                z[3+j]=2*abs(R[j]);
                z[6+j]=abs(V[j]);
            }
            for(int j=1;j<11;j++){
                assert(z[j]%8==0);z[j]/=8;
            }
            result.insert(z);
        });
    });
}
void init() {
    for(int i=0;i<7;i++)for(int &t:fu[i])cin>>t;
    for(int k=0;k<10;k++){
        int i;cin>>i;
        for(int &t:U[i])cin>>t;
    }
    assert(cin&&U.size()==10);
    setup();
    for(auto [i,u]:U){
        solve(i,0,1);
        if(i<600)for(int r:{0,5,10})solve(i,r,2);
    }
    assert(orders.size()==1138);
    F b=x*x-expand(x*x,G[4]);
    assert(residue(b)!=F{});
}
}
#ifndef OCT60_MORE
int main(){
    using namespace low;
    init();
    for(int h:{8,10,24}){
        Vec<4> counts{};int n=0;set<Pattern> results;
        for(auto& [H,I]:orders)if(index2(H)==h){
            rows(H,*I.begin()<600?1:2,results,counts);n++;
        }
        cout<<h<<" "<<n;
        for(int a:counts)cout<<" "<<a;
        cout<<" "<<results.size()<<"\n";
        for(auto z:results){
            for(int v:z)cout<<v<<" ";
            cout<<"\n";
        }
    }
}
#endif
