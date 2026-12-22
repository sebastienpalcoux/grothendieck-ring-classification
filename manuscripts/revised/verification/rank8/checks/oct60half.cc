#define OCT60_MORE
#include "oct60low.cc"

namespace halfcase {
using namespace low;
using Refined=Vec<12>;
using Eq4=Rows<8>;

// For these four classes the second moment at (sigma,theta)
// is even when the appropriate quadratic coefficient vanishes.
void moments(int code,F u){
    assert(code==1414||code==1535||code==1969||code==1992);
    while(residue(u)!=one)u=u*generator;
    vector<F> next{u};
    for(int n=2;n<=4;n++){
        vector<F> z;
        for(auto&v:next)for(auto&b:lifts[n-1])z.push_back(v*b);
        next.swap(z);
    }
    F a=code<1900?s:s*(2*phi-one);
    int count=0;
    assert(next.size()==16384);
    for(auto&v:next){
        F q=v*pi;
        if(rem(dot(q,tr),32)||rem(dot(q*a,tr),32))continue;
        ++count;
        F w=expand(q,G[2])*expand(v,G[4])*inverse(v);
        assert(rem(dot(w-q,tr),64)==32);
    }
    assert(count==1024);
}

set<Pattern> initial,keep;
set<Refined> isolated,other;

// Vacuum coefficients D + iE of the fourth rotation.
// The two right sides are for 2D and 2E respectively.
int value6(const Vec<6>& u,const Row& R){
    int a=scale*u[5];
    for(int j=0;j<5;j++)a+=u[j]*R[j];
    return a;
}
vector<Row> fourth(const Eq4& a,int col,const Row& lo,const Row& hi){
    vector<Row> out;
    int m=16*scale;
    for(int i=5;i<int(a.size());i++)if(rem(a[i][col],m))return out;
    Row x{};
    auto visit=[&](auto& self,int i)->void{
        if(i<0){out.push_back(x);return;}
        int d=a[i][i],u=a[i][col];
        assert(d>0);
        for(int j=i+1;j<5;j++)u-=a[i][j]*x[j];
        u=rem(u,m);
        if(u%d)return;
        int step=max(1,m/d);
        for(x[i]=lo[i]+rem(u/d-lo[i],step);x[i]<=hi[i];x[i]+=step)self(self,i-1);
    };
    visit(visit,4);
    return out;
}
void refine(const Basis& H,const set<int>& codes,const Row& R,const Row& V){
    Eq4 a;
    for(auto& b:H){
        F q=expand(b*b,G[3]),qq=expand(q*q,G[3]);
        auto u=feature(b),v=feature(q),w=feature(qq);
        for(int i=0;i<8;i++){
            F t{};
            for(int j=0;j<5;j++)t[j]=2*u[i][j];
            int x=value6(w[i],R),y=value6(v[i],V);
            t[5]=x+y-2*scale*u[i][5];
            t[6]=x-y;
            a.push_back(t);
        }
    }
    echelon(a,5,mod);
    Row l,t;l.fill(-scale);t.fill(scale);
    const auto D=fourth(a,5,l,t), E=fourth(a,6,l,t);
    for(auto A:D)for(auto B:E){
        Refined z{};
        Row N=A,M=B;
        for(int i=2;i<5;i++){N[i]=-B[i];M[i]=A[i];}
        bool ok=true;
        for(int i=0;i<2;i++){
            int u=scale+2*V[i]+N[i]-abs(M[i]); // 4t
            if(u<4*max({R[i],-2*R[i],V[i]})||u<2*(V[i]+N[i]))ok=false;
            z[i]=u;z[i+5]=4*R[i];z[i+7]=4*V[i];
        }
        for(int i=2;i<5;i++){
            int u=scale-N[i]-abs(M[i]); // 2a
            if(u<4*abs(R[i])||u+2*N[i]<2*abs(V[i]))ok=false;
            z[i]=2*u;z[i+7]=4*N[i];
        }
        if(!ok)continue;
        for(int& x:z){assert(x%16==0);x/=16;}
        bool only=N[0]==scale&&N[1]==scale&&N[3]==-scale&&
                    abs(N[2])==scale&&N[2]==-N[4];
        if(only){
            for(auto code:codes)assert((code<1900)==(N[2]==scale));
            isolated.insert(z);
        }else other.insert(z);
    }
}
void cases(const Basis& H,const set<int>& codes){
    for(int i=0;i<8;i++)assert(contains(H,scale*mon(i)));
    auto a=equations(H);
    Row lo={-32,-32,-32,-32,-32},hi={64,64,32,32,32};
    enumerate(a,lo,hi,nullptr,[&](const Row& R){
        if(!vacuum(R,14)||R[1]==scale)return;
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
            if(min({abs(V[2]),abs(V[3]),abs(V[4])})==scale)return;
            Pattern z{2,R[0],R[1],V[0],V[1]};
            for(int j=2;j<5;j++){
                z[3+j]=2*abs(R[j]);
                z[6+j]=abs(V[j]);
            }
            for(int j=1;j<11;j++){assert(z[j]%8==0);z[j]/=8;}
            initial.insert(z);
            if(keep.count(z))refine(H,codes,R,V);
        });
    });
}
template<class Data> void output(const Data& data){
    cout<<data.size()<<"\n";
    for(const auto& q:data){
        for(int x:q)cout<<x<<" ";
        cout<<"\n";
    }
}
}
int main(){
    using namespace halfcase;
    for(int i=0;i<7;i++)for(int &t:fu[i])cin>>t;
    for(int k=0;k<10;k++){
        int i;cin>>i;
        for(int &t:U[i])cin>>t;
    }
    assert(cin&&U.size()==10);
    int n;cin>>n;
    for(int i=0;i<n;i++){
        Pattern w;
        for(int& x:w)cin>>x;
        keep.insert(w);
    }
    assert(cin&&int(keep.size())==n);
    setup();
    for(auto [i,u]:U)if(i/256%2){solve(i,0,1);moments(i,u);}
    int count=0;
    for(auto& [H,I]:orders)if(index2(H)==14){count++;cases(H,I);}
    assert(count==10);
    output(initial);output(isolated);output(other);
}
