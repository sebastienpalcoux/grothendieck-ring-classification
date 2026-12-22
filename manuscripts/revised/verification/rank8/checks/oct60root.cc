// A quadratic element in the octic order of conductor 60.
#define OCT60_FURTHER
#include "oct60gram.cc"

namespace fifth {
using namespace gg;

// Signed test in the orthogonal complement of the first two columns.
using D=Vec<7>;
using Mat=array<D,7>;
int scalar(D x,D y){
    int r=0;for(int j=0;j<7;j++)r+=x[j]*y[j];
    return r;
}
void matrices(){
    D c{1,1,1,1,1,0,0};
    vector<D> rows[2],weights;
    for(int i=0;i<78125;i++){
        D a;
        int w=0;
        for(int j=0,r=i;j<7;j++,r/=5){a[j]=(r%5)-2;w+=a[j]*a[j];}
        if((w==4||w==5)&&!scalar(a,c))rows[w-4].push_back(a);
    }
    D r{};
    auto add=[&](auto& self,int j,int t)->void{
        if(j==7){if(t<5)weights.push_back(r);return;}
        for(r[j]=0;r[j]<=t;r[j]++)self(self,j+1,t-r[j]);
    };
    add(add,0,5);
    Mat B;
    int count=0,signs=0;
    vector<D> s[64];
    for(int i=0;i<64;i++){
        D u;for(int j=0;j<7;j++)u[j]=i>>j&1?-1:1;
        if(abs(scalar(c,u))!=1)continue;
        for(auto w:weights){
            for(int j=0;j<7;j++)w[j]*=u[j];
            s[i].push_back(w);
        }
    }
    auto small=[&](D w){
        int a=scalar(w,c),b=0,m=0;
        for(int j=0;j<7;j++){m+=abs(w[j]);b+=w[j]*scalar(w,B[j]);}
        int t=1000000*scalar(w,w)-200000*a*a+(b<0?447213:447214)*b;
        return t<185200*m*m;
    };
    auto rec=[&](auto& self,int j)->void{
        if(j==7){
            count++;
            for(auto& L:s)if(!L.empty()){
                signs++;assert(any_of(L.begin(),L.end(),small));
            }
            return;
        }
        for(auto& x:rows[1-c[j]]){
            bool ok=true;
            for(int i=0;i<j&&ok;i++)
                ok=x[i]==B[i][j]&&scalar(B[i],x)==-c[i]*c[j];
            if(ok){B[j]=x;self(self,j+1);}
        }
    };
    rec(rec,0);
    cout<<count<<" "<<signs<<"\n";
}

void residues(){
    F z=::U.at(1791);
    while(residue(z)!=one)z=z*generator;
    int n=0;
    for(F a:lifts[1])for(F b:lifts[2])for(F c:lifts[3]){
        F q=z*a*b*c;
        if(rem(dot(q,tr),32)||rem(pairing(q,2*phi-one),32))continue;
        F t=inverse(q);
        bool ok=true;
        for(auto&g:G)for(auto&h:G)
            if(rem(dot(expand(q,g)*expand(q,h)*t,tr),32))ok=false;
        if(!ok)continue;
        F v=q-expand(q,G[2]);v=v+expand(v,G[4]);
        assert(any_of(v.begin(),v.end(),[](int a){return a%16!=0;}));
        n++;
    }
    cout<<n<<"\n";
}

// Upper bound in millionths, times P.
ll bound(const Z&z){
  ll t=z[T], r=z[R], v=z[V];
  ll cost=P*447214LL
    +(t+2*r)*544332+(t-r)*620633+(t-v)*516398;
  cost+=z[T+2]*866026LL+(z[T+2]+z[N+2])*577351LL;
  cost+=z[T+3]*1612452LL+(z[T+3]+z[N+3])*894428LL;
  cost+=z[T+4]*387299LL+(z[T+4]+z[N+4])*258199LL;
  return cost;
}

ll cnt[6]{};
struct Test:Check{
    using Check::Check;
    void finish(){
        cnt[1]++;
        if(!z[T+4])return;
        cnt[2]++;
        if(bound(z)<4511000LL*P)return;
        cnt[3]++;
        Regular w;assert(w.setup(z,5));
        if(w.induction())return;
        cnt[4]++;
        for(int i=2;i<5;i++)assert(z[T+i]+z[N+i]==0);
        cnt[5]++;
    }
  void visit(int l){
     if(l<5){finish();return;}
     int d=l%5;
     ll u=0;for(int k=l+1;k<31;k++)u-=ll(a[l][k])*z[k];
     int b=a[l][l],t=rem(u,M);
     if(t%b)return;
     int step=M/b;
     int low=-P,hi=P,r=z[R+d],v=z[V+d],n=z[N+d];
     if(l>=B){}else if(l>=N){
        low=d<2?2*(2*max({r,-2*r,v})-v)-P:2*abs(v)-P;
        hi=d<2?P:P-4*abs(r);
        low+=abs(z[B+d]);hi-=abs(z[B+d]);
     }else if(l>=T){
        low=minT(d,r,v,n);hi=maxT(d,v,n,z[B+d]);
     }else{
        low=abs(z[B+d]);hi=P-through(d,z[T+d],v,n);
     }
     for(z[l]=low+rem(t/b-low,step);z[l]<=hi;z[l]+=step){
        if(l>=N&&l<B){
           int x=z[l];if(minT(d,r,v,x)>maxT(d,v,x,z[B+d]))continue;
        }
        visit(l-1);
     }
  }
  void test(){
     for(int l=30;l>=20;l--)if(!acceptsrow(l))return;
     visit(19);
  }
};
void cases(Basis H,int f){
 auto a=low::equations(H);
 low::Row lo={-32,-32,-32,-32,-32},hi={64,64,32,32,32};
 vector<Vec<10>> rows;
 low::enumerate(a,lo,hi,nullptr,[&](const low::Row& r){
    if(r[0]==64||r[1]!=0||!low::vacuum(r,16))return;
    low::Row l,t;
    for(int i=0;i<2;i++){
       l[i]=2*max(r[i],-2*r[i])-64;t[i]=64;
    }
    for(int i=2;i<5;i++)l[i]=-(t[i]=64-2*abs(r[i]));
    low::enumerate(a,l,t,&r,[&](const low::Row& v){
       if(min({abs(v[2]),abs(v[3]),abs(v[4])})==64)return;
       cnt[0]++;
       Vec<10> q{};
       for(int i=0;i<5;i++){q[i]=r[i];q[i+5]=v[i];}
       rows.push_back(q);
    });
 });
 if(rows.empty())return;
 Test w(H,f);
 for(auto q:rows){
    for(int i=0;i<10;i++)w.z[20+i]=q[i]*128;
    w.test();
 }
}
void run(){
    for(int i=0;i<7;i++)for(int& a:fu[i])cin>>a;
    for(int k=0;k<10;k++){int i;cin>>i;for(int&u: ::U[i])cin>>u;}
    assert(cin&&::U.size()==10);
    matrices();
    setup();residues();
    solve(1791,0,1);
    setupstable();field();
    int m=0;
    for(auto& [H,codes]:orders)if(index2(H)==16&&contains(H,2*phi-one)){
        m++;cases(H,2);
    }
    cout<<m;
    for(ll n:cnt)cout<<" "<<n;
    cout<<"\n";
}
}
#ifndef OCT60_ROOT_EXTRA
int main(){fifth::run();}
#endif
