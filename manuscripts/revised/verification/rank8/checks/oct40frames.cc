// Joint C, V columns for lines 8 and 12 at conductor forty.
#define OCT40LOCAL
#include "oct40local.cc"
namespace Frames {
using namespace Cubic;
using E=Row<4>; // W8,WR,2Re WJ,2Im WJ off induction
using Cost=Row<11>; // C five squared, V 8,R,J squared, C/V cross R,J
int size(int h){
    int m=0;
    for(int g=0;g<8;g++)for(int t:{1,-1}){
        bool ok=true;
        for(int i=0;i<5;i++)if(h>>i&1)
            if(weight(i+1,g)!=t*(i<3?1:2))ok=false;
        if(ok)m++;
    }
    assert(m&&8%m==0);return 8/m;
}
Cost cost(Z a,E b){
    Cost v{};for(int i=0;i<7;i++)v[ordinal(i)]+=a[i]*a[i];
    v[5]=b[0]*b[0];v[6]=b[1]*b[1];v[7]=b[2]*b[2]+b[3]*b[3];
    v[8]=a[2]*b[1];v[9]=a[5]*b[2]+a[6]*b[3];v[10]=a[5]*b[3]-a[6]*b[2];
    return v;
}
bool fits(Cost v){
    for(int j=0;j<8;j++)if(v[j]<0)return false;
    return v[2]*v[6]>=v[8]*v[8]&&v[4]*v[7]>=v[9]*v[9]+v[10]*v[10];
}
bool first(Z a){
    for(int g=0;g<8;g++)for(int t:{1,-1}){
        Z x{};
        for(int i=0;i<3;i++)x[i]=weight(i+1,g)*a[i];
        for(int i:{3,5}){
            int s=(i==5&&g>=4?-1:1)*(g&2?-1:1);
            x[i]=s*(g%2?a[i+1]:a[i]);
            x[i+1]=s*(g%2?-a[i]:a[i+1]);
        }
        if(t*x<a)return false;
    }
    return true;
}
F entries(E b){
    F u{};
    for(int g=0;g<8;g++)u[g]=(g>=4?-1:1)*(b[0]+(g%2?-b[1]:b[1])+(g&2?-1:1)*b[2+g%2]);
    return u;
}
vector<int> ratios(fr a,F b,int n){
    for(int i=valuation(a[0]);i>0;i--)for(auto& y:a)y=divide(y);
    vector<int> t;
    for(int k=1;k<8;k++){
        fr c{};for(int g=0;g<8;g++)c[g]=a[plusG(g,k)]*inv(a[g])-zi;
        for(int i=0;i<4;i++)for(int j=i;j<4;j++){
            root h{};
            for(int g=0;g<8;g++)h=h+(b[plusG(g,i)]*b[plusG(g,j)])*c[g];
            for(int x:h){assert(x%(8/n)==0);t.push_back(rem2(x/(8/n),64));}
        }
    }
    return t;
}
struct Part{Z c;E b;int n,k;Cost v;vector<int> charges;};
struct Case{
    int p;
    Linear linear;K vac;Cost cap{};
    vector<Part> L;
    vector<int> need,use;
    Row<4> hist{};
    long long leaves=0;
    Case(Basis A,K vac,int p):p(p),linear(A),vac(vac){
        cap={640,p==8?512:1536,(p==8?1024:2048)-8*vac[2]*vac[2],
              (p==8?2048:1024)-8*vac[3]*vac[3],1024,p==8?8:0,p==8?8:0,32};
        F b=p==8?F{4,0,0,0,4}:F{6,0,2,0,2,0,-2,0};
        need=ratios(row(vac,16),b,8);
        for(int h=1;h<32;h++)rows(h);
    }
    void match(Z a,int h){
        if(!first(a))return;
        auto d=raw(a);
        int k=valuation(d[0]);if(k!=valuation(d[1])||(k!=2&&k<6))return;
        Cost v=cost(a,{});
        for(int j=0;j<5;j++)if(!!v[j]!=(h>>j&1))return;
        assert(a[1]%8==0);
        int s=p==8?-a[1]/8:0;
        for(int u=-2;u<=2;u++)for(int l=-4;l<=4;l++)for(int w=-4;w<=4;w++){
            if(!s&&!u&&!l&&!w)continue;
            if(((s+u+l)|(s+u+w))%2)continue;
            if(p==12&&u)continue;
            int mask=h|(u?4:0)|((l||w)?16:0);
            int n=size(mask);
            E b{s,u,l,w};Cost f=n*cost(a,b);
            if(!fits(cap+(-1)*f))continue;
            L.push_back({a,b,n,k,f,ratios(d,entries(b),n)});
        }
    }
    void rows(int h){
        int n=size(h);Z a{},b{};
        for(int i=0;i<7;i++){
            int j=ordinal(i);
            if(h>>j&1)b[i]=isqrt(cap[j]/n);
        }
        auto rec=[&](auto&& self,int i)->void{
            if(i<0){match(a,h);return;}
            a[i]=0;int u=linear.L[i][i],s=inner(linear.L[i],a);
            if(s%u)return;
            int step=128/u;
            for(int w=-b[i]+rem2(b[i]-s/u,step);w<=b[i];w+=step){a[i]=w;self(self,i-1);}
        };
        rec(rec,6);
    }
    void hit(){
        leaves++;
        for(int i=0;i<(int)need.size();i++){
            int v=need[i];for(int j:use)v+=L[j].charges[i];if(v%64)return;
        }
        if(p==8){
            int k=0;
            for(int j:use){
                auto r=L[j];int x=abs(r.b[0]),y=abs(r.b[1]);
                assert(x==y);
                if(!x)continue;
                if(x==1)assert(r.k==2);
                else assert(x==2&&r.n==2&&r.k==6);
                if(k)assert(x==k);
                k=x;
            }
            assert(k);hist[k-1]++;return;
        }
        int type=0;int seen=0;
        for(int j:use){
            auto r=L[j];int t=r.b[2]*r.b[2]+r.b[3]*r.b[3];
            if(r.k==2){assert(r.n==8&&t==4);type=1;continue;}
            assert(r.k==6&&r.n==4);
            int mask=0;for(int i=0;i<5;i++)if(r.v[i])mask|=1<<i;
            if(t==8){assert(mask==2);type=2;continue;}
            assert(t==4);
            if(mask==17){assert((r.c==Z{-8,0,0,0,0,-8,-8}));seen|=1;}
            else{assert(mask==24);assert((r.c==Z{0,0,0,-8,-8,-8,8}));seen|=2;}
            type=3;
        }
        assert(type&&int(use.size())==1+(type==3));
        if(type==3)assert(seen==3);
        hist[type-1]++;
    }
    void search(Cost v,int pos=0,int start=0){
        int h=5;while(h<8&&!v[h])h++;
        if(h==8){hit();return;}
        for(int i=h==pos?start:0;i<(int)L.size();i++)if(L[i].v[h]){
            Cost w=v+(-1)*L[i].v;if(!fits(w))continue;
            use.push_back(i);search(w,h,i);use.pop_back();
        }
    }
    void run(){
        search(cap);
        cout<<"line "<<p<<" c "<<vac[2]<<" "<<vac[3]<<" rows "<<L.size()
            <<" leaves "<<leaves<<" counts "<<hist[0]<<" "<<hist[1]<<" "<<hist[2]<<endl;
    }
};
void signs5(Basis A){
    for(int m=0;m<128;m++){
        F x=one;
        for(int j=1;j<8;j++)if(m>>(j-1)&1)x=x+A[j];
        for(int s:masks.at(proj(x,4)))assert(s==0||s==170);
    }
}
}
int main(){
    prepare();masks=classes0(4);
    auto A=orders(2,4);
    assert(A.size()==502);
    for(int u:{105,229}){
        auto a=*next(A.begin(),u);
        Frames::signs5(a);
        for(int p:{8,12})for(int c:{-16,0,16})for(int d:{-16,-8,0,8,16}){
            if((c&&p==8)||(u==229&&p==12&&d))continue;
            if((u==105)!=(abs(d)==8))continue;
            cout<<"order "<<u<<" ";
            Frames::Case(a,K{-4,-8,c,d,0},p).run();
        }
    }
}
