// Restore the remaining coordinates on the first support. C++17, assertions.
// Arguments are the projection catalog, lifts for the second case after
// octmultipartial, and the path for the surviving lifts.
#define OCTMULTIPARTIAL_INCLUDE
#include "octmultipartial.cc"
namespace adj120 {
using namespace partial120;

// The seven unknowns, in reverse order of elimination, are u60, u12,
// z on the companion mode, z8, z60, z12 and z5.
struct Grid{
   int q,l,s,b,m;
   static constexpr int mod=System::m;
   System u;
   four120::Tri<21> T{mod};
   array<int,21> vars{},id{};
   int k=0;
   Grid(const System&v,Tag t,int l):q(l==3?4:l==6?3:5),l(l),s(t[0]),b(t[2]),m(section120::mask(t)),u(v){
      for(int i=0;i<7;i++)if(!(m>>label[i]&1))for(int j=0;j<3;j++)u.vanish(i+7*j);
      auto add=[&](int j){vars[k]=j;id[j]=k++;};
      for(int j:{13,7,8,9,q+7,14,15})add(j);
      int h=k;
      for(int j=7;j<14;j++)if(j!=13&&j!=7&&j!=8&&j!=9&&j!=q+7)add(j);
      for(int j=16;j<21;j++)add(j);
      for(int j=0;j<7;j++)add(j);
      assert(k==21);
      k=h;
      for(auto&r:u.T.A){
          System::Row v{};for(int i=0;i<21;i++)v[i]=r[vars[i]];T.add(v);
      }
      T.reduce();assert(k==7);
   }
};
struct Filter{
   Grid G;
   int n,q,s;
   F x{},z{},h{};
   array<int,21> vars{};
   array<int,7> lim;
   vector<array<int,7>> rows;
   Filter(const System&u,const Option&o,int l):G(u,o.t,l),n(o.t[4]),q(G.q),s(G.s),x(o.x){
      assert(s==2||s==4);
      h[2]=64;h[q]=64*G.b;
      for(int i=0;i<7;i++){
         vars[G.id[i]]=x[i];vars[G.id[14+i]]=h[i];
      }
      for(int i=0;i<G.k;i++){
          int j=G.vars[i];
          lim[i]=isqrt((j==13?8192:j<14?(j==9||j==7+q?16384:24576):32768)/s);
      }
      rec(G.k-1);
   }
   void rec(int j){
      if(j==4){
         F u{};u[0]=h[0];u[1]=h[1];
         auto v=local_row(u);
         if(PS::sval(v[0])<=n||PS::sval(v[4])<=n)return;
      }
      if(j<0){
         auto v=local_row(z);
         if(PS::sval(v[0])<=n||PS::sval(v[4])<=n)return;
         rows.push_back({z[6],z[0],z[1],z[2],z[q],h[0],h[1]});return;
      }
      auto&r=G.T.A[j];U t=0;
      for(int i=j+1;i<21;i++)t-=r[i]*vars[i];
      t&=G.mod-1;if(t%r[j])return;
      int step=G.mod/r[j],p=lim[j];
      for(int l=-p+rem2(int(t/r[j])+p,step);l<=p;l+=step){
           vars[j]=l;
           int i=G.vars[j];if(i<14)z[i-7]=l;else h[i-14]=l;
           rec(j-1);
      }
   }
};
struct Selections:Whole{
    using Whole::Whole;
    struct Group{
        vector<const Option*> A;
        F sq;
        int w,r;
    };
    vector<Group> chosen0;
    set<const Option*> all;
    void save(const F&sq)override{
       int w=8,r=0;for(auto z:chosen){
           int t=z->t[0],b=z->t[2];w-=t*b*b;r+=t*b*z->x[q];all.insert(z);
       }
       chosen0.push_back({chosen,sq,w,r});
    }
};

// The residual Gram matrices for the four even modes and for five.
using R7=array<int,7>;
struct Mat3{
   ll xx,zz,uu,xz,xu,zu;
   void sub(int s,int x,int z,int u){
       xx-=s*x*x;zz-=s*z*z;uu-=s*u*u;
       xz-=s*x*z;xu-=s*x*u;zu-=s*z*u;
   }
   bool psd()const{
       if(min({xx,zz,uu})<0)return false;
       if(xx*zz<xz*xz||xx*uu<xu*xu||zz*uu<zu*zu)return false;
       return xx*zz*uu+2*xz*xu*zu>=xx*zu*zu+zz*xu*xu+uu*xz*xz;
   }
};
struct Gram{
   array<Mat3,5> g;
   Gram(const LowRecord&r,const Signed&a,int q){
       constexpr int k[]={12,13,3,5,4,6};
       for(int h=0;h<4;h++){
          int i=h==3?q:h;
          assert(r.p[k[i]]%2048==0);
          ll B=r.p[k[i]]/2048,A=32-B,X=a.xy[i],Y=a.xy[i+6];
          g[h]={8*(32*A-X*X),32*(32*B-Y*Y),128*A*B,-16*X*Y,32*B*X,-64*A*Y};
       }
       assert(r.p[9]%4096==0&&r.p[8]%2048==0);
       ll v=r.p[9]/2048,t=(32+v)/2,x=r.p[8]/2048;
       g[4]={4*32*(t+x)-8*x*x,8*(1024-v*v),0,8*x*(32-v),0,0};
   }
   bool sub(const Filter&z,const R7&y){
       int q=z.q,s=z.s;auto&x=z.x;
       g[3].sub(s,x[q],y[4],z.h[q]);if(!g[3].psd())return false;
       g[2].sub(s,x[2],y[3],64);if(!g[2].psd())return false;
       g[0].sub(s,x[0],y[1],y[5]);if(!g[0].psd())return false;
       g[1].sub(s,x[1],y[2],y[6]);if(!g[1].psd())return false;
       g[4].sub(s,x[6],y[0],0);return g[4].psd();
   }
};

// Eight linear projections of the first and second moments at rotation two.
// Store the eight residues modulo 64 in the low six bits of each byte.
struct TraceTest{
   using Hash=uint64_t;
   constexpr static Hash mask=0x3f3f3f3f3f3f3f3fULL;
   static Hash sub(Hash x,Hash y){return (x+0x4040404040404040ULL-y)&mask;}
   static Hash add(Hash x,Hash y){return (x+y)&mask;}
   static Hash part(const vector<int>&id,int l,int b,int n,const Mat&C,const Mat&B){
      constexpr int K=8;
      static const auto matrix=[](){
        array<array<U,K>,160>M{};U u=759026;
        for(auto&v:M)for(U&x:v){u=u*1664525+1013904223;x=u>>26;}
        return M;
      }();
      Mat f{},r{},z{};Z extra[8][3]{};
      for(int g:id){
         auto k=four120::Pair::shrink(C[g],n).inv();
         f[g]=k*k.bar();z[g]=f[g]*U(b<0?(g==0?18:2):(1+b*sign(g,2^l)));
         for(int j=0;j<3;j++)extra[g][j]=four120::Pair::shrink(C[g^(1<<j)],n)*k;
      }
      for(int i=0;i<8;i++)r[i]=four120::Pair::shrink(B[i],n);
      array<U,K> code{};
      int k=0;
      for(int i=0;i<8;i++){
         Z t[5]{};
         for(int g:id){
            Z a=r[g^i]*r[g].bar(),v=a*z[g];
            t[0]=t[0]+v;t[1]=t[1]+v*(a*f[g]);
            for(int j=0;j<3;j++)t[2+j]=t[2+j]+v*extra[g][j];
         }
         for(int j=0;j<5;j++){
            Z a=t[j]*U(j==1?1:2);
            for(U c:{a.a,a.b,a.c,a.d}){
               auto&v=matrix[k++];
               if(c&63)for(int h=0;h<K;h++)code[h]+=v[h]*c;
            }
         }
      }
      assert(k==160);Hash p=0;for(auto v:code)p=p*256+(v&63);return p;
   }
   static Hash goal(const LowRecord&r,const Signed&a,int l){
      F u=mirror120::column(r,a),z{};
      for(int i=0;i<6;i++)z[i]=2*a.xy[i+6];
      z[6]=r.p[9]/2048;z[7]=32;
      auto C=local_row(u),B=local_row(z);
      vector<int> id;for(int g=0;g<8;g++)if(sign(g,2^l)>0)id.push_back(g);
      for(auto y:B)assert(y.div(2));
      F h{};h[0]=2*(32-r.p[12]/1024);h[1]=2*(32-r.p[13]/1024);
      // At rotation four the constant coefficient has contributions
      // from the constant mode and five, the imaginary one from 12,60.
      auto v=local_row(h);
      assert((v[0]*four120::root[2]+Z{32}).pos());
      return sub(0,part(id,l,-1,0,C,B));
   }
   static Hash val(const Option&o,int l,const R7&d){
      auto C=local_row(o.x);auto [s,a,b,h,n]=o.t;
      F z{};z[6]=d[0];z[0]=d[1];z[1]=d[2];z[2]=d[3];z[l==3?4:l==6?3:5]=d[4];
      auto B=local_row(z);auto id=reps(o.t);
      return part(id,l,b,n,C,B);
   }
};

// Join combinations with opposite residues, subtracting the costs at
// every step. Retain repetitions of the same row.
struct Join:TraceTest{
   using Choices=map<Hash,vector<R7>>;
   struct Store{
      Filter t;
      const Option&o;
      vector<Hash> keys;
      Store(const System&u,const Option&o,int l):t(u,o,l),o(o){}
      Choices good(const Gram&G){
          Choices H;
          if(keys.empty())keys.resize(t.rows.size(),-1);
          int i=-1;
          for(auto&r:t.rows){
             ++i;auto g=G;if(!g.sub(t,r))continue;
             if(keys[i]==Hash(-1))keys[i]=val(o,t.G.l,r);
             H[keys[i]].push_back(r);
          }
          return H;
      }
   };
   map<const Option*,Store>T;
   const Selections&A;
   Join(const Selections&a,const System&u):A(a){for(auto z:A.all)T.try_emplace(z,u,*z,a.l);}
   struct Items{
      const Store*w;Choices x;
      Items(Store&s,const Gram&G):w(&s),x(s.good(G)){}
   };
   bool complete(const Gram&Q,const Items**L,int n,Hash z){
      auto&a=*L[0];
      if(n<=1){
         auto it=a.x.find(z);if(it==a.x.end())return false;
         for(auto&v:it->second){auto g=Q;if(g.sub(a.w->t,v))return true;}
         return false;
      }
      for(auto&[h,B]:a.x){
         auto p=sub(z,h);if(n==2&&L[1]->x.count(p)==0)continue;
         for(auto&v:B){
            auto g=Q;if(g.sub(a.w->t,v)&&complete(g,L+1,n-1,p))return true;
         }
      }
      return false;
   }
   int check(const LowRecord&r,const Signed&a,Hash h){
       Goal p(A.l,r,a);Gram Q(r,a,A.q);int q=A.q;
       map<const Option*,Items> d;
       int ok=0;
       for(auto&b:A.chosen0){
           if(!partial120::Half::le(b.sq,p.B)||b.w*(p.B[q]-b.sq[q])<(8*p.h-b.r)*(8*p.h-b.r))continue;
           assert(b.A.size()<=4);const Items*L[4];int n=0;
           for(auto z:b.A){
               auto&h=d.try_emplace(z,T.at(z),Q).first->second;
               if(h.x.empty())break;
               L[n++]=&h;
           }
           if(n!=(int)b.A.size())continue;
           ok=1;
           for(int i=1;i<n;i++)for(int j=i;j&&L[j]->x.size()<L[j-1]->x.size();j--)
               swap(L[j],L[j-1]);
           if(complete(Q,L,n,h)){
               return 2;
           }
       }
       return ok;
   }
};

void run(const char*catalogue,const char*file,const char*dst){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(catalogue);auto O=basefour::orders(5,0);
   map<tuple<int,int,F>,vector<int>> groups;
   Clip C;
   vector<Signed> lifts;
   vector<int> keep;
   ifstream f(file,ios::binary);assert(f);
   Signed a;
   while(a.read(f)){
      auto&r=L.at(a.pos-1);auto&p=r.p;
      int l=other(p);assert(l);
      int e=C.tighten(r,a,l);
      F x{l,p[10],p[11],p[12]>0,p[13]>0,p[9]==D,
         ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
      groups[{r.id,e,x}].push_back(int(lifts.size()));
      lifts.push_back(a);keep.push_back(1);
   }
   assert(f.eof()&&lifts.size()==320850);
   map<Basis,Check> allowed;
   map<pair<int,Basis>,GlobalLists> bank;
   map<int,array<int,5>> report;
   for(auto&[key,J]:groups){
      auto [id,e,x]=key;int l=x[0],mx=x[1]/2048;
      auto&E=C.E.at(e);auto&r=L.at(lifts[J.front()].pos-1);
      auto&counts=report[l];
      auto b=allowed.try_emplace(E,E).first->second.allowed;
      System u;u.parity(O.at(id),E);u.known(r.p);
      if(!(b>>l&1)||!u.divisible(64)){counts[0]+=J.size();continue;}
      ++counts[1];
      assert(!(x[1]%2048));
      LocalLists A(u,l,mx);
      auto&g=bank.try_emplace(make_pair(l,E),E,l).first->second;
      vector<Plan>P;
      for(auto&plan:A.plans){
         int t=0;bool odd=false;
         for(auto&v:plan){
            t+=v[0]*v[2]*v[2];
            if((v[1]+v[2])%2)odd=true;
         }
         if(t==8&&!odd)continue;
         if(g.passes(plan)){
            for(auto&v:plan)assert((v[0]==2||v[0]==4)&&v[1]==1);
            P.push_back(plan);
         }
      }
      assert(!P.empty());
      Selections S(P,u,l,mx);S.run();
      Join H(S,u);
      for(int j:J){
          auto&a=lifts[j];auto&v=L.at(a.pos-1);
          auto w=H.goal(v,a,l);
          assert(!w);
          int h=H.check(v,a,w);
          ++counts[h+2];
          if(h!=2)keep[j]=0;
      }
   }
   cout<<"Adjoint "<<C.E.size()<<" "<<groups.size()<<endl;
   for(auto&[l,r]:report){
      cout<<"Companion "<<l;for(int x:r)cout<<" "<<x;cout<<endl;
   }
   ofstream o(dst,ios::binary);assert(o);
   int n=0;set<int> pos,ids;set<Basis>E;
   for(int j=0;j<int(lifts.size());j++)if(keep[j]){
      ++n;auto&a=lifts[j];a.write(o);
      auto&r=L.at(a.pos-1);
      pos.insert(a.pos);ids.insert(r.id);E.insert(r.E);
   }
   o.close();assert(o);
   cout<<"Second "<<n<<" "<<pos.size()<<" "<<ids.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIADJOINT_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);adj120::run(argv[1],argv[2],argv[3]);
}
#endif
