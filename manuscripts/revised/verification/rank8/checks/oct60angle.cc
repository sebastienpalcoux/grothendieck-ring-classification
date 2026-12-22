// Three dyadic tests on the paired induction vectors, at conductor 60.
// To embed, include oct60gram.cc first and define OCT60_ANGLE_EXTRA.
#ifndef OCT60_ANGLE_EXTRA
#define OCT60_FURTHER
#include "oct60gram.cc"
#endif
namespace angle60 {
using namespace gg;
constexpr int d=32, m=4*d*d;
using Sig=array<unsigned short,24>;
void add(Sig& a,const Sig& b,int md){
    for(int i=0;i<24;i++)a[i]=rem(a[i]+b[i],md);
}
int eta(int g){return g&2?-1:1;}

// Local coefficients on the input pair E_k, output i, ratio lambda_h.
void contribute(Sig&z,const Gs&c,const Gs* v=nullptr,const Gs* r=nullptr){
    Ga lambda[2];
    for(int i=0;i<2;i++){
        Ga b=c[i+2]*c[0].inv();int j=c[0].norm(),u=j&-j;
        assert(j&&b.zero(u));
        lambda[i]=(Ga{b.a/u,b.b/u}*rem(invodd(j/u),m)).red(m);
    }
    for(int l=0;l<8;l++){
        int i=2*(l%4),k=2*(l/4);
        Ga f=lambda[l%2],f2=(f*f).red(m),f4=(f2*f2).red(m);
        auto product=[&](const Gs& a){return a[i]*(a[k]+a[k^1]).inv();};
        Ga x=product(c),p=x*f,p2=x*f2,p4=x*f4;
        if(v){
            Ga y=product(*v),q=product(*r);
            p2=p2-y*f;p4=p4+y*f2-q*f*2;
        }
        z[l]=rem(z[l]+4LL*p.a,m);
        z[l+8]=rem(z[l+8]+2LL*p2.a,m);
        z[l+16]=rem(z[l+16]+p4.a,m);
    }
}
// A second input, the half-sum of I and W.
void half(Sig&z,const Gs&c,const Gs* v=nullptr,const Gs* r=nullptr,int g=-1){
    int K=0;
    if(v)K=d;
    else for(int l=0;l<8;l++)K+=eta(l)*c[l].a;
    for(int l=0;l<8;l++){
        int i=2*(l%4),h=l/4+2;
        Ga b=c[h]*c[0].inv();int j=c[0].norm(),u=j&-j;
        assert(j&&b.zero(u));
        Ga f=(Ga{b.a/u,b.b/u}*rem(invodd(j/u),2*m)).red(2*m);
        Ga f2=(f*f).red(2*m),f4=(f2*f2).red(2*m);
        Ga x=c[i]*K,p=x*f,p2=x*f2,p4=x*f4;
        if(v){
            int k=d*(1+eta(g));Ga y=(*v)[i]*k,q=(*r)[i]*k;
            p2=p2-y*f;p4=p4+y*f2-q*f*2;
        }
        z[l]=rem(z[l]+4LL*p.a,2*m);
        z[l+8]=rem(z[l+8]+2LL*p2.a,2*m);
        z[l+16]=rem(z[l+16]+p4.a,2*m);
    }
}
struct Row {
    Orbit orbit;
    Sig contribution[2]{};
    int repeats=0,regular=0;
    bool pure=false;
    explicit Row(Orbit o):orbit(move(o)){
        for(auto&c:orbit.rows){contribute(contribution[0],c);half(contribution[1],c);}
        if(!orbit.cost[1])return;
        auto&c=orbit.rows[0];
        int h=0;bool theta=false,cyclic=false,tau=false;
        for(int g=0;g<8;g++){
            bool ok=true;
            for(int i=0;i<8;i++)
                if(!(c[i]-c[dd[i][g]]*eta(g)).zero(4096))ok=false;
            if(ok){h++;theta|=g==4;cyclic|=(g&2)!=0;tau|=g==1;}
        }
        assert(h*int(orbit.rows.size())==8);
        repeats=theta?(cyclic?4:2):1;
        regular=tau?h/2:h;
        pure=h==8&&orbit.cost[1]==256;
    }
};

// Enumerate the off-induction rows, by default with nonzero even part.
// The mask records exactly the nonconstant modes in their support.
vector<Row> enumerate(const Basis&H,D5 caps={2048,1024,512,512,512},bool all=false){
    Rows<7> a;
    for(F v:H){
        auto u=low::feature(v),w=low::feature(act(2,v));
        for(int i=0;i<8;i++)a.push_back({u[i][0],w[i][0],u[i][1],
                          u[i][2],u[i][3],w[i][3],u[i][4]});
    }
    echelon(a,7,mod);
    vector<Row> out;
    Coord x{};
    for(int mask=1;mask<32;mask++)if(all||(mask&3)){
        int h=0;
        for(int g=0;g<8;g++){
            int j=g/2,b=(g&1)*2;
            int p[5]={j,2*j,b,j+b,2*j+b},v=-1;
            bool fixed=true;
            for(int l=0;l<5;l++)if(mask>>l&1){
                if(v<0)v=p[l]&3;
                if((v&1)||((p[l]&3)!=v))fixed=false;
            }
            if(fixed)h++;
        }
        assert(h&&8%h==0);
        D5 cap=caps;
        for(int l=0;l<5;l++)cap[l]=(mask>>l&1)?cap[l]*h/8:0;
        auto visit=[&](auto& self,int i)->void{
            if(i<0){
                Orbit o=gg::orbit(x);
                if(!o.rows.empty()){
                    assert(int(o.rows.size())*h==8);
                    out.emplace_back(move(o));
                }
                return;
            }
            int num=0,b=a[i][i];
            for(int j=i+1;j<7;j++)num-=x[j]*a[i][j];
            num=rem(num,2*d);
            if(num%b)return;
            int step=max(1,2*d/b);
            int slots[7]={0,0,1,2,3,3,4},l=slots[i];
            bool first=i==0||i==4;
            int lim=cap[l]-(first?x[i+1]*x[i+1]:0),r=0;
            while((r+1)*(r+1)<=lim)r++;
            for(x[i]=-r+rem(num/b+r,step);x[i]<=r;x[i]+=step){
                if(i!=1&&i!=5&&!x[i]&&(!first||!x[i+1])&&(mask>>l&1))continue;
                self(self,i-1);
            }
        };
        visit(visit,6);
    }
    return out;
}

// Ceiling of the square root of a/b after scaling by 10^5.
ll radical(ll a,ll b){
    const ll scale=100000;
    ll lo=0,hi=5000000;
    assert(0<=a&&0<b&&hi*hi*b>=scale*scale*a);
    while(lo<hi){
        ll h=(lo+hi)/2;
        if(h*h*b>=scale*scale*a)hi=h;else lo=h+1;
    }
    return lo;
}
bool angular(const Z&z){
    int r=z[R],t=z[T],v=z[V],u=z[T+2],a=z[T+3],b=z[T+4];
    const Vec<2> pairs[]={{1,0},{40,1},{7,4},{5,4},{37,8}};
    for(auto [x,y]:pairs){
        ll L=2LL*((t+2*r)*radical(x*x+y*y,15)
                 +(t-r)*radical(x*x+4*y*y,15)+3*(t-v)*radical(y*y,15));
        L+=3LL*(u*radical(x*x,12)+b*radical(x*x,60)+a*radical(x*x,5));
        L+=3LL*((u+z[N+2])*radical(y*y,3)+(a+z[N+3])*radical(4*y*y,5)
                         +(b+z[N+4])*radical(y*y,15));
        L+=3LL*P*(y*radical(1,5)+(x-y)*radical(400,5*57*57));
        if(L+30LL*P<3LL*P*(x+y)*100000)return true;
    }
    return false;
}
using Options=map<Sig,int>;
struct Engine {
    vector<Row> rows;
    explicit Engine(const Basis&H):rows(enumerate(H)){}
    Engine(const Basis&H,const D5&cap):rows(enumerate(H,cap,true)){}
    Options pack(D5 cap,const vector<const Row*>&items,const Sig& start,int mode,int extra=0)const{
        vector<const Row*> choices;
        for(auto r:items)if((!mode||r->orbit.cost[1])&&below(r->orbit.cost,cap))choices.push_back(r);
        Options table;
        auto rec=[&](auto&self,D5 cost,const Sig&s,int i,int last,int flag)->void{
            if((mode||!cost[0])&&!cost[1]){
                auto&f=table[s];f=max(f,flag);return;
            }
            for(int j=i;j<int(choices.size());j++){
                auto& a=*choices[j];
                if(!below(a.orbit.cost,cost))continue;
                int t=j==i?last+1:1;
                int cutoff=extra?a.regular:a.repeats;
                int f=cutoff&&t>=cutoff&&!(a.pure&&extra==2);
                auto z=s;add(z,a.contribution[mode],m*(1+mode));
                self(self,minus5(cost,a.orbit.cost),z,j,t,max(flag,f));
            }
        };
        rec(rec,cap,start,0,0,0);
        return table;
    }
    // With force, test separation even if the original linear bounds
    // cannot exclude it. In that case status 2 only certifies separation.
    int status(const Z&z,int extra=0,const vector<const Row*>*ready=nullptr,
               bool force=false)const{
        if((z[V]!=P&&z[V]!=0)||z[V+1]!=P||z[R+1]!=0)return 0;
        int mode=z[V]==0;
        assert(z[T+1]==P);
        if(mode&&!angular(z)&&!force)return 0;
        Regular w;
        if(!w.setup(z,5))return 1;
        auto sh=shells(z,d);
        if(sh[0].cost[0]<0)return 1;
        vector<const Row*> items;
        if(ready){
            for(auto r:*ready)if((r->orbit.cost[0]||r->orbit.cost[1])&&
                (below(r->orbit.cost,sh[0].cost)||below(r->orbit.cost,sh[1].cost)))
                items.push_back(r);
        } else for(auto& r:rows)
           if((below(r.orbit.cost,sh[0].cost)||below(r.orbit.cost,sh[1].cost))
                 &&gg::accepts(r.orbit,w))items.push_back(&r);
        Sig first{};
        for(int g=0;g<8;g++){
            Gs c,v,r;
            for(int i=0;i<8;i++){
                c[i]=w.a[0][dd[i][g]];
                v[i]=w.a[1][dd[i][g]];
                r[i]=w.a[2][dd[i][g]];
            }
            if(mode)half(first,c,&v,&r,g);
            else contribute(first,c,&v,&r);
        }
        auto A=pack(sh[0].cost,items,first,mode,extra);
        if(A.empty())return 1;
        auto B=pack(sh[1].cost,items,Sig{},mode);
        bool any=false;
        for(auto& [a,k]:A){
            Sig b=a;
            for(auto&x:b)x=rem(-x,m*(1+mode));
            auto it=B.find(b);if(it==B.end())continue;
            any=true;
            if(k)return 0;
        }
        if(!any)return 1;
        return (force||angular(z))?2:0;
    }
};
bool accept(const Basis&H,const Z&z){
    if((z[V]!=P&&z[V]!=0)||z[V+1]!=P||z[R+1])return true;
    static Basis last=H;
    static Engine current(H);
    if(last!=H){current=Engine(H);last=H;}
    return current.status(z)==0;
}
}
#ifndef OCT60_ANGLE_EXTRA
int main(){
    gg::setupstable();gg::field();
    int count;
    while(cin>>count){
        Basis H;
        for(auto&w:H)for(auto&x:w)cin>>x;
        angle60::Engine e(H);
        Vec<3> n{};
        for(int i=0;i<count;i++){
            gg::Z z{};z[gg::X]=gg::P;
            for(int j=5;j<30;j++)cin>>z[j];
            assert(cin);
            auto a=e.status(z);n[a]++;
            cout<<a<<" ";
        }
        cout<<"\n";
    }
}
#endif
