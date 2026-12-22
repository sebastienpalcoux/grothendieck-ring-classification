// Three half masses at valuation seven. Local ratios on short orbits.
// C++17 with assertions. Input split projections, solitary signed lifts,
// and destination for surviving signed lifts.
#define OCTMULTICLIP_INCLUDE
#include "octmulticlip.cc"
namespace threehalf120 {
using namespace clip120;

int vlam(F p,int h){
 auto c=local_row(p);
 int a=48;
 auto y=c[0].inv(),z=c[h].inv();
 for(int l=1;l<8;l++)a=min(a,four120::PS::sval(y*c[l]-z*c[h^l]));
 return a;
}
struct Shape{
  int s,h,a,b,c;
  int mask=0;
  int n=-1, xa=-96;
  F unit{};
  int wt()const{return s*a*a;}
  auto sig()const{return tie(s,h,a,b,c,n,xa);}
  bool operator<(const Shape&x)const{return sig()<x.sig();}
};
// Shape.b and Shape.c are carried at twice the actual U entries.
struct Kind{
  int h,B,C,kb,kc;
  int m;

  Kind(int h):h(h){
     assert(h==7||h==11||h==13);
     B=h==13?6:3;C=h==7?6:7;
     kb=indexof(B);kc=indexof(C);

     m=h==11?1:h==7?5:4;
  }
  vector<Shape> all()const{
     vector<Shape> out;
     for(int s:{1,2,4})for(int t=0;t<8;t++){
         if(s==1&&t)continue;
         if(s==2&&(!t||t==2))continue;
         if(s==4&&!t)continue;
         int mask=0;
         for(int i=1;i<8;i++)if(s==1?i==2:s==2?(i==2||i==t):sign(t,2^i)>0)mask|=1<<i;
         for(int a:{1,2})if(a*a*s<=4)
         for(int b=0;b<=4;b++)if((!b||mask>>B&1)&&b*b*s<=32)
         for(int c=0;c<=4;c++)if((!c||mask>>C&1)&&c*c*s<=32&&(c+b)%2==0){
             Shape z{s,t,a,b,c};
             z.mask=mask;z.unit[2]=2*a;z.unit[kb]=b;z.unit[kc]=c;out.push_back(z);
         }
     }
     return out;
  }
};
// Eliminate z and u except for the prescribed value at 8.
struct Lin{
   static constexpr int m=System::m;
   Tri<21> L{m};
   bool valid=false;
   Shape r;
   F bounds{},x{},p{};
   vector<pair<Shape,F>> rows;
   explicit Lin(System z,Shape t,F y,F c,F b):r(t),p(y){
      for(int i=0;i<7;i++){
         if(!(r.mask>>label[i]&1))for(int j=0;j<3;j++)z.vanish(i+7*j);
         if(i>=2&&i<=5){
            System::Row w{};w[14+i]=2*r.a;w[16]-=r.unit[i];z.T.add(w);
            if(b[i]==16){
               if(abs(y[i])==16){w={};w[i]=U(-4*signum(y[i]));w[14+i]=1;z.T.add(w);}
               if(abs(c[i])==16){w={};w[7+i]=U(2*signum(c[i]));w[14+i]=1;z.T.add(w);}
            }
         }
         int q=i==6?4608:(32-b[i])*256;
         bounds[i]=isqrt(q/t.s);
      }
      for(auto v:z.T.A){
         System::Row w{};int j=0;
         for(int i=7;i<21;i++)if(i!=16)w[j++]=v[i];
         for(int i=0;i<7;i++)w[19-i]=v[i];
         w[20]=v[16];L.add(w);
      }
      L.reduce();
      valid=64*t.a%int(m/L.A[20][20])==0;
      if(valid)rec(0,b);
   }

   void rec(int i,const F&b){
      if(i==7){

         auto c=local_row(x);
         int v=four120::PS::sval(c[0]);
         if(v!=four120::PS::sval(c[4]))return;
         int wmax=20;
         for(int j:{-1,1})for(int k:{-1,1}){
             int h=(2*r.a+j*r.b+k*r.c)/2;
             if(h)wmax=min(wmax,4*(4+ord2(abs(h))));
         }
         if(v>=wmax)return;
         r.n=v;r.xa=x[2];rows.push_back({r,x});return;
      }
      auto&t=L.A[19-i];U y=U(-64*r.a)*t[20];
      for(int k=0;k<i;k++)y-=t[19-k]*U(x[k]);
      y&=m-1;int q=t[19-i];if(y%q)return;
      int d=m/q,lim=bounds[i],v=-lim+rem2(int(y/q)+lim,d);
      for(x[i]=v;x[i]<=lim;x[i]+=d){
         int a=2*x[i]-r.unit[i]*p[i];
         if(i>=2&&i<=5&&b[i]==16&&r.s*a*a>(32-r.s*r.unit[i]*r.unit[i])*(512-2*p[i]*p[i]))continue;
         rec(i+1,b);
      }
   }
};
struct Task{
 int p;
 Kind kind;
 F b{},x{},y{};
 System z;

 vector<int> U;
 Task(int p,int h):p(p),kind(h){}
};

bool divisible(System z,int b,initializer_list<int> ids){
    System::Row v{};
    for(int i:ids)v[14+i]=System::m/b;
    return !z.T.add(v);
}

struct Runner {
 vector<Basis> O;
 vector<LowRecord> L;
 vector<Signed> lifts;
 vector<bool> keep;
 vector<Task> T;
 Runner(const char*projections,const char*records){
   low120::init();
   O=basefour::orders(5,0);
   L=catalog(projections);
   ifstream f(records,ios::binary);assert(f);
   Signed a;
   map<int,vector<int>> by;
   while(a.read(f)){
      auto&r=L.at(a.pos-1);int h=triple120::which(r);
      if(h)by[a.pos-1].push_back(lifts.size());
      lifts.push_back(a);
      keep.push_back(!h);
   }
   assert(f.eof());
   map<pair<int,Basis>,System> sys;
   for(auto&[p,R]:by){
      auto&r=L[p];int h=triple120::which(r);
      for(int j:{0,1,2,7})assert(!r.p[j]);
      Kind k(h);
      auto[it,c]=sys.try_emplace(make_pair(r.id,r.E));
      if(c)it->second.parity(O.at(r.id),r.E);
      System lin=it->second;lin.known(r.p);
      for(int j:{k.kb,k.kc})assert(divisible(lin,32,{j}));
      bool direct=divisible(lin,64,{k.kb,k.kc});
      map<pair<F,F>,vector<int>> all;
      for(int i:R){
         auto&a=lifts[i];
         if(!direct)assert(vlam(column(r,a),2)<16);
         F x{},y{};
         for(int j:{2,k.kb,k.kc}){
            x[j]=a.xy[j];y[j]=a.xy[6+j];
         }
         all[{x,y}].push_back(i);
      }
      for(auto&[z,t]:all){
         T.emplace_back(p,h);auto&v=T.back();
         v.x=z.first;v.y=z.second;
         v.U=move(t);
         v.b=F{r.p[12],r.p[13],r.p[3],r.p[5],r.p[4],r.p[6]};
         for(int&j:v.b){assert(j%2048==0);j/=2048;}
         v.z=lin;
      }
   }
 }
 void finish(const char*file){
    ofstream f(file,ios::binary);assert(f);
    set<int> ids,orders;
    set<Basis> lat;
    int n=0;
    for(size_t i=0;i<keep.size();i++)if(keep[i]){
        auto&a=lifts[i];a.write(f);
        auto&r=L.at(a.pos-1);
        n++;ids.insert(a.pos);orders.insert(r.id);lat.insert(r.E);
    }
    f.close();assert(f);
    cout<<"Remaining "<<n<<" "<<ids.size()<<" "<<orders.size()<<" "<<lat.size()<<endl;
 }
};

using Mat=four120::Mat;
using Z=four120::Z;
// Three pairs, 35 products in four power-basis coordinates.
using Sig=array<unsigned char,420>;
Sig sub(Sig a,const Sig&b,int s=-1){
    for(int i=0;i<420;i++)a[i]=(a[i]+s*b[i])&127;
    return a;
}
struct Mom{
  Mat z[8];
  Mom(F x,int n){
     auto v=local_row(x);
     for(auto&u:v)u=four120::Pair::shrink(u,n);
     for(int g=0;g<8;g++){
        auto y=v[g].inv();z[0][g]=Z{1};
        for(int h=1;h<8;h++)z[h][g]=v[h^g]*y-Z{U(sign(4,h))};
     }
  }
  using Weights=array<F,3>;
  Sig apply(const Weights&W,int mult)const{
      Sig v{};int k=0;
      for(int h=1;h<8;h++)for(int i=0;i<=h;i++){
         int m=h==i?1:2;
         Z u[3]{};
         for(int g=0;g<8;g++){
            auto y=z[h][g]*z[i][g];
            for(int j=0;j<3;j++)u[j]=u[j]+y*U(W[j][g]);
         }
         for(auto a:u){
            assert(a.div(mult));
            for(U x:{a.a,a.b,a.c,a.d})v[k++]=(x/mult*m)&127;
         }
      }
      return v;
  }
  Sig off(const Kind&k,const Shape&s)const{
      Weights W;
      for(int g=0;g<8;g++){
         int b=s.b*sign(2^k.B,g),c=s.c*sign(2^k.C,g);
         W[0][g]=s.a*(2*s.a+b+c);
         W[1][g]=2*s.a*b;
         W[2][g]=2*s.a*c;
      }
      return apply(W,8/s.s);
  }
  Sig target(const Kind&k)const{
      Weights W;
      auto a=[&](int b){for(int h=1;h<8;h++)if(sign(2,h)==-1&&sign(k.B,h)==(b==1?1:-1)&&sign(k.C,h)==(b==2?1:-1))return h;assert(false);};
      int B=a(1),C=a(2);
      for(int g=0;g<8;g++){
         int p=4*((g==0)+(g==k.m))-sign(2,g);
         W[0][g]=2*p*(sign(2,g)+sign(k.B,g)+sign(k.C,g)-8*(g==0));
         W[1][g]=4*p*(sign(k.B,g)-4*((g==0)+(g==B)));
         W[2][g]=4*p*(sign(k.C,g)-4*((g==0)+(g==C)));
      }
      return apply(W,1);
  }
};
struct Item{
  Sig m;int x,b,c;
  vector<Shape> src;
  auto sig()const{return tie(x,m,b,c,src);}
  bool operator<(const Item&w)const{return sig()<w.sig();}
};
using Tags=vector<Shape>;
struct Scan{
 Task&t;
 set<Item> rows[5];
 map<pair<int,Sig>,set<Tags>> H;

 Scan(Task&T):t(T){
   for(auto w:t.kind.all()){
      Lin g(t.z,w,t.x,t.y,t.b);
      for(auto&[s,x]:g.rows){
          auto m=Mom(x,s.n).off(t.kind,s);
          rows[s.wt()].insert({m,s.a*s.s*x[2],s.s*s.b*s.b,s.s*s.c*s.c,{s}});

      }
   }
   for(int k:{1,2})for(auto&x:rows[k])for(auto&y:rows[k])if(!(y<x)){
       if(x.b+y.b>32||x.c+y.c>32)continue;
       Tags t=x.src;t.insert(t.end(),y.src.begin(),y.src.end());sort(t.begin(),t.end());
       rows[k*2].insert({sub(x.m,y.m,1),x.x+y.x,x.b+y.b,x.c+y.c,t});
   }
   for(auto&w:rows[4])H[{w.x,w.m}].insert(w.src);
 }
 set<Tags> plans(Sig z){
   set<Tags> out;
   for(auto&[k,W]:H){
      auto y=H.find({8*t.x[2]-k.first,sub(z,k.second)});
      if(y==H.end()||y->first<k)continue;
      for(auto&p:W)for(auto&q:y->second){
         Tags a=p;a.insert(a.end(),q.begin(),q.end());sort(a.begin(),a.end());
         int b=0,c=0,n=0,x=0;
         for(auto&v:a){
            b+=v.s*v.b*v.b;c+=v.s*v.c*v.c;
            x+=v.s*v.xa*v.xa;if(v.n&&v.a==1)n++;
         }
         if(b>32||c>32||!n||x>4096-8*t.x[2]*t.x[2])continue;
         out.insert(a);
      }
   }
   return out;
 }
};

void run(const char*projections,const char*records,const char*output){
 Runner A(projections,records);
 map<int,array<int,3>> counts;
 for(auto&t:A.T){
    Scan s(t);auto&r=A.L[t.p];
    auto&v=counts[t.kind.h];
    ++v[0];
    map<Sig,bool> answer;
    for(int i:t.U){
        auto m=Mom(column(r,A.lifts[i]),0);
        for(int j=1;j<8;j++)for(auto&z:m.z[j])assert(z.div(2));
        auto[it,b]=answer.try_emplace(m.target(t.kind));
        if(b)it->second=!s.plans(it->first).empty();
        ++v[1];
        if(it->second){
            assert(t.x[2]==0&&t.y[2]==-16);
            ++v[2];A.keep[i]=true;
        }
    }
 }
 for(auto&[h,v]:counts)
    cout<<"Three "<<h<<" "<<v[0]<<" "<<v[1]<<" "<<v[2]<<endl;
 A.finish(output);
}
}
#ifndef OCTMULTITHREEHALF_INCLUDE
int main(int argc,char**argv){
 assert(argc==4);
 threehalf120::run(argv[1],argv[2],argv[3]);
}
#endif
