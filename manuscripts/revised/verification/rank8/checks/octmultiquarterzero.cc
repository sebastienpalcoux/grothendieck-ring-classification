// All four short columns even at conductor 120. C++17, assertions enabled.
// Inputs: projection catalog, frame records and third records.
#define OCTMULTIQUARTERLINK_INCLUDE
#include "octmultiquarterlink.cc"
namespace quarterzero120 {
using namespace quarterlink120;
using quarterlink120::Input;
using quarterlink120::Traits;
using quarterlink120::Low;
using quarterlink120::PS;
using quarterlink120::Datum;
using quarterlink120::XList;
using quarterlink120::Hash;
using quarterlink120::Test;

// The class modulo pi^6, after multiplication by rho^2.
int cls(F x){
    int v=0;
    for(int i:times2(x,power(rho,2,4),4))v=4*v+i;
    return v;
}
struct Leading {
    Basis W;
    map<pair<int,int>,set<int>> M;
    Leading(const Basis&E):W(doubled(E)){
       int count=0;
       induction(W).each([&](F z){
          z=residue(z,16);if(!six120::C.good(z,0,true))return false;
          auto p=second120::profile(z,0,true);assert(p);
          assert(!(p->first&1)&&leading2(p->first,p->second));++count;
          return false;
       });
       assert(count);
    }
    bool possible(const Datum&d){
       if(!d.t[2])return false;
       auto [it,fresh]=M.try_emplace(make_pair(d.mask,d.n));
       auto&Q=it->second;
       if(fresh){
          int m=d.mask,n=d.n;
          F base=times2(power(residue(half(power(rho,4,32)),16),n/4,16),
                        2*phi-::one,16);
          auto L=kernel(W,m);
          for(int j=0;j<n;j++)cut(L);
          Slice(L,n).each([&](F z){
              z=residue(z,16);if(!six120::C.good(z,n,false))return false;
              auto p=second120::profile(z,n,false);assert(p);
              if((p->first&1)||!leading2(p->first,p->second))return false;
              F y=times2(z,base,16);
              for(int g:{1,2,4})if(cls(act(g,y)-y))return false;
              Q.insert(cls(y));Q.insert(cls((-1)*y));
              return false;
          });
       }
       return Q.count(cls(four120::Space::cv(local_row(d.x)[0].divide(d.n/4))));
    }
};

// Test the diagonal entry at the vacuum. Only the weights and
// coefficient indices determine the linear combinations modulo 64.
void addvac(Hash&z,const Mat&v,int g,int n){
   if(!n)return;
   static array<Hash,70> L=[](){
      U seed=199617;array<Hash,70> v{};
      for(auto&x:v)x=Hash::gen(seed);
      return v;
   }();
   int j=0;
   const Z a=v[g].inv();
   for(int k=1;k<8;k++){
       Z p=a*v[g^k]-Z{U(sign(4,k))};assert(p.div(2));
       Z y=(p*p).divide(1);
       for(U b:{p.a,p.b,p.c,p.d,y.a,y.b,y.c,y.d})z.add(L[j++],n*n*int(b&63));
       for(int b:{int(l0(p)&127),int(l1(p)&127)})z.add(L[j++],n*n*(b*b/2));
   }
}
Hash vacuum(const Traits&t){
    Hash h;
    addvac(h,t.C,0,6);addvac(h,t.C,2,2);
    return Hash{}-h;
}
struct Sum {
    Hash v;
    F xx{};
    Sum operator+(const Sum&s)const{return {v+s.v,xx+s.xx};}
    bool bound(const Traits&t)const{
        for(int i=0;i<7;i++)if(xx[i]>t.xn[i])return false;
        return true;
    }
};
struct Row {
    Datum d;
    Sum u;
    int active=0;
    bool lead;
    array<Hash,4> b{};
    Row(const Datum&r,Leading&L):d(r),lead(L.possible(d)){
       Test y(d);
       for(int i=0;i<7;i++)u.xx[i]=d.s*d.x[i]*d.x[i];
       for(int i=0;i<4;i++)if(d.t[i+2]){
           assert(d.t[i+2]==2);
           active|=1<<i;
           b[i]=quarterlink120::row(d,y,i+2).h;
       }
       assert(__builtin_popcount(active)<=d.s/2);
       for(int j:y.G)for(int l:{j,j^2})
           addvac(u.v,y.y,l,quarterlink120::weight(d,l)/2);
    }
};
bool ratios(const Datum&d){
    auto c=local_row(d.x);
    for(int h=1;h<8;h++)
        if(PS::sval(c[h]-c[0]*U(sign(4,h)))<d.n+6)return false;
    return true;
}
using List=vector<Sum>;
struct Search {
    const Traits&t;
    int pairmask;
    vector<Row> C;
    array<vector<int>,4> small;
    array<List,16> part;
    array<Hash,4> goal;
    Hash last;
    Search(const Traits&t,Low v,Leading&L,int m):t(t),pairmask(m),last(vacuum(t)){
        for(int i=2;i<6;i++){
            goal[i-2]=target(t,i);
            v.vanish(i+7);
            edge120::System::Row w{};w[i+14]=128;v.T.add(w);
        }
        static auto ms=masks();
        for(int i=2;i<6;i++){
            XList X(t,i);
            for(auto [a,s]:ms)if((a&16)&&(a>>label[i]&1)&&(s==2||s==4))
                X.begin(v,a,s);
            for(auto&d:X.rows)if(first(d)==i&&!(d.n%4)&&ratios(d)){
                assert(d.n<=12);
                int n=C.size();
                C.emplace_back(d,L);
                if(d.s==2)small[i-2].push_back(n);
            }
        }
        // A lone type uses three groups of two, or one of each size.
        for(auto&S:small)
           for(int a:S)for(int b:S)if(b<=a)for(int c:S)if(c<=b)
              check(C[a].active,{a,b,c});
        for(int a=0;a<int(C.size());a++)if(C[a].d.s==4){
            int k=C[a].active,i=ord2(k);
            for(int b:small[i]){
                if(k==(1<<i))check(k,{a,b});
                else for(int c:small[ord2(k^(1<<i))])
                    check(k,{a,b,c});
            }
        }
    }
    void check(int m,initializer_list<int> rows){
       Sum z;
       for(int k:rows)z=z+C[k].u;
       if(!z.bound(t))return;
       for(int i=0;i<4;i++)if(m>>i&1){
           Hash h;int x=0;
           bool n0=false,n4=false,extra=false,lead=false;
           for(int k:rows){
              const auto&r=C[k];if(!(r.active>>i&1))continue;
              x+=r.d.s*r.d.x[i+2];
              h=h+r.b[i];lead|=r.lead;
              if(!r.d.n)n0=true;
              else if(r.d.s==2||!(r.d.mask&34)){
                  n4|=r.d.n==4;
                  extra|=r.d.n>4||__builtin_popcount(r.active)==2;
              }
           }
           if(x!=4*t.X[i+2]||h<goal[i]||goal[i]<h)return;
           if(!i&&!lead)return;
           if((pairmask>>i&1)&&!n0&&(!n4||!extra))return;
       }
       part[m].push_back(z);
    }
    bool joined(const List&a,const List&b,const List&c,const List&d)const{
       if(a.empty()||b.empty()||c.empty()||d.empty())return false;
       map<Hash,vector<F>> H;
       for(auto&x:a)for(auto&y:b){
           auto p=x+y;if(p.bound(t))H[p.v].push_back(p.xx);
       }
       for(auto&x:c)for(auto&y:d){
           auto p=x+y;if(!p.bound(t))continue;
           auto it=H.find(last-p.v);if(it==H.end())continue;
           for(auto&u:it->second)if((p+Sum{{},u}).bound(t))return true;
       }
       return false;
    }
    bool solve()const{
       List unit(1);
       if(joined(part[1],part[2],part[4],part[8]))return true;
       for(int i=1;i<15;i++)if(__builtin_popcount(i)==2){
           int j=15-i,a=j&-j;
           if(joined(part[i],unit,part[a],part[j-a]))return true;
           if(i<j&&joined(part[i],unit,part[j],unit))return true;
       }
       return false;
    }
};
bool paired(const Low&u,int j){
    auto T=u.T;edge120::System::Row w{};
    w[16]=w[j+14]=128;
    return !T.add(w);
}
void run(const char*prefix,const char*frame,const char*third){
   Input A(prefix,frame,third);
   map<int,Leading>K;
   array<ll,5> cnt[2]{};
   for(int j=0;j<int(A.A.size());j++){
       auto&a=A.A[j];auto&r=A.L.at(a.pos-1);if(mass(r)[5]!=8)continue;
       int e=A.index(j,3);if(e<0)continue;
       auto u=A.system(e,j);if(exact(u,60)>=7)continue;
       Traits t(r,a,3);t.tighten(u);
       assert(paired(u,4)!=paired(u,5));
       int h=paired(u,5);
       auto&L=K.try_emplace(e,A.R.E.at(e)).first->second;
       Search s(t,u,L,h?6:5);
       auto&v=cnt[h];++v[0];v[1]+=s.C.size();
       for(auto&B:s.part)v[2]+=B.size();
       v[3]+=!s.part[1].empty();
       v[4]+=s.solve();
   }
   for(auto&v:cnt){
       cout<<"Even";for(auto k:v)cout<<" "<<k;cout<<endl;
       assert(!v[4]);
   }
   assert(cnt[0][0]==1940&&cnt[1][0]==2324);
}
}
#ifndef OCTMULTIQUARTERZERO_INCLUDE
int main(int n,char**v){
   assert(n==4);
   quarterzero120::run(v[1],v[2],v[3]);
}
#endif
