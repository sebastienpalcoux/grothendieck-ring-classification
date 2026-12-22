// Two half masses at denominator eight and positive L5. C++17.
// Inputs: catalog and the two files of octmultilossclose.
// Last argument is the path for the surviving lifts.
#define OCTMULTILOSSPAIR_INCLUDE
#include "octmultilosspair.cc"
#define OCTMULTISCALAR_INCLUDE
#include "octmultiscalar.cc"
namespace lossadj120{
using namespace partial120;
using losspair120::mode;using losspair120::Low;
Goal fix(int l,const LowRecord&r,const Signed&a){
   Goal g(l,r,a);g.B[6]-=r.p[7]/32;return g;
}
using adj120::TraceTest;
using adj120::Mat3;
using adj120::Selections;
using four120::PS;
// The earlier grid with u5 as the eighth coordinate.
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
      for(int j:{13,7,8,9,q+7,14,15,20})add(j);
      int h=k;
      for(int j=7;j<14;j++)if(j!=13&&j!=7&&j!=8&&j!=9&&j!=q+7)add(j);
      for(int j=16;j<20;j++)add(j);
      for(int j=0;j<7;j++)add(j);
      assert(k==21);
      k=h;
      for(auto&r:u.T.A){
          System::Row v{};for(int i=0;i<21;i++)v[i]=r[vars[i]];T.add(v);
      }
      T.reduce();assert(k==8);
   }
};
struct Filter{
   Grid G;
   int n,q,s;
   F x{},z{},h{};
   array<int,21> vars{};
   array<int,8> lim;
   vector<array<int,8>> rows;
   Filter(const System&u,const Option&o,int l):G(u,o.t,l),n(o.t[4]),q(G.q),s(G.s),x(o.x){
      assert(s==2||s==4);
      h[2]=64;h[q]=64*G.b;
      for(int i=0;i<7;i++){
         vars[G.id[i]]=x[i];vars[G.id[14+i]]=h[i];
      }
      for(int i=0;i<G.k;i++){
          int j=G.vars[i];
          lim[i]=isqrt((j==13?8192:j==20?8192:j<14?(j==9||j==7+q?16384:24576):32768)/s);
      }
      rec(G.k-1);
   }
   void rec(int j){
      if(j==4){
         for(int g=0;g<8;g++){
            int v=sign(1,g)*h[0]+sign(5,g)*h[1]+2*sign(4,g)*h[6];
            assert(v%4==0);
            if(PS::sval(Z{U(v/4)})<=n)return;
         }
      }
      if(j<0){
         auto v=local_row(z);
         if(PS::sval(v[0])<=n||PS::sval(v[4])<=n)return;
         rows.push_back({z[6],z[0],z[1],z[2],z[q],h[0],h[1],h[6]});return;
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
using R8=array<int,8>;
// At conductor five the extra coordinate is on scale q, not 2q.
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
       ll v=r.p[9]/2048,d=r.p[7]/2048,t=(32-d+v)/2,h=32-2*d,x=r.p[8]/2048;
       g[4]={4*32*(t+x)-8*x*x,8*(32*(32-d)-v*v),8*(1024-h*h),8*x*(32-v),8*x*(32-h),8*v*(32-h)};
   }
   bool sub(const Filter&z,const R8&y){
       int q=z.q,s=z.s;auto&x=z.x;
       g[3].sub(s,x[q],y[4],z.h[q]);if(!g[3].psd())return false;
       g[2].sub(s,x[2],y[3],64);if(!g[2].psd())return false;
       g[0].sub(s,x[0],y[1],y[5]);if(!g[0].psd())return false;
       g[1].sub(s,x[1],y[2],y[6]);if(!g[1].psd())return false;
       g[4].sub(s,x[6],y[0],y[7]);return g[4].psd();
   }
};

struct Join:TraceTest{
   using Choices=map<Hash,vector<R8>>;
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
             if(keys[i]==Hash(-1))keys[i]=val(o,t.G.l,{r[0],r[1],r[2],r[3],r[4],r[5],r[6]});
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
       Goal p=fix(A.l,r,a);Gram Q(r,a,A.q);int q=A.q;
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


bool rational(F x,int l,F y){
    auto C=local_row(x),Q=local_row(y);
    Z z{};
    for(int g=0;g<8;g++)if(sign(g,2^l)>0)z=z+Q[g]*C[g].inv()*U(g?2:18);
    return !((z.b|z.c|z.d)&31);
}
void run(const char*catalogue,const char*file,const char*flags,
         const char*dst){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);

   map<pair<int,int>,coord120::Lists> joint;
   map<int,scalar120::Bank> mix;
   auto L=catalog(catalogue);auto O=basefour::orders(5,0);
   map<tuple<int,int,F>,vector<int>> groups;
   Clip C;
   vector<Signed> lifts;
   vector<int> old,keep,prior;
   ifstream f(file,ios::binary),g(flags,ios::binary);assert(f&&g);
   Signed a;
   while(a.read(f)){
      int k=g.get();assert(k==0||k==4);
      old.push_back(k);keep.push_back(0);prior.push_back(0);
      lifts.push_back(a);
      if(!(k&4))continue;
      auto&r=L.at(a.pos-1);auto&p=r.p;
      int l=mode(r);assert(l);
      int e=C.tighten(r,a,l);
      F x{l,p[10],p[11],p[12]>0,p[13]>0,p[9]+p[7]==D,
         ll(D)*((D-p[7]+p[9])/2+p[8])==2LL*p[8]*p[8]};
      groups[{r.id,e,x}].push_back(int(old.size())-1);
   }
   assert(f.eof()&&g.get()<0&&old.size()==139708);
   map<Basis,Check> allowed;
   map<pair<int,Basis>,GlobalLists> bank;
   map<int,array<int,7>> report;
   for(auto&[key,J]:groups){
      auto [id,e,x]=key;int l=x[0],mx=x[1]/2048;
      auto&E=C.E.at(e);auto&r=L.at(lifts[J.front()].pos-1);
      int q=l==3?4:5;auto&counts=report[l];counts[0]+=J.size();
      for(int j:J){
         auto&v=L.at(lifts[j].pos-1);auto&t=v.p;
         assert(t[7]==D/8&&t[12]<=3*D/4&&t[13]<=3*D/4&&t[8]<0&&t[9]<=7*D/8);
         assert(t[0]==0&&t[1]==0&&t[2]==0&&t[5]==0);
      }

      auto b=allowed.try_emplace(E,E).first->second.allowed;
      Low u;u.parity(O.at(id),E);u.known(r.p);
      assert((b>>l&1)&&u.divisible(64));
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
      if(P.empty())continue;
      map<F,vector<int>> refined;
      for(int j:J){
         auto&a=lifts[j];
         refined[partial120::bits(L.at(a.pos-1),a,q)].push_back(j);
      }
      counts[2]+=refined.size();
      for(auto&[sat,B]:refined){
         auto v=u;force(v,sat,q);

         auto&lists=joint.try_emplace(make_pair(e,l),E,l).first->second;
         auto&tables=mix.try_emplace(e,E).first->second;
         if(v.matching(l))continue;
         Selections S(P,v,l,mx);S.run();
         map<Plan,vector<Selections::Group>> U;
         for(auto&b:S.chosen0){
            Plan p;for(auto c:b.A)p.push_back(c->t);U[p].push_back(b);
         }
         S.chosen0.clear();
         Join H(S,v);
         for(auto&[p,Q]:U){
            bool special=balance120::special(l,p);
            set<pair<int,int>> codes;
            if(special)codes=lists.solve(p[0],p[1]);
            for(int j:B){

               auto&a=lifts[j];auto&r=L.at(a.pos-1);
               // goal also checks that the fourth rotation is a nonunit.
               // Replacing the constant 32 there by 28 gives the same test.
               auto w=H.goal(r,a,l);
               F row=mirror120::column(r,a);
               auto c=local_row(row);assert((c[0]-Z{1}).div(2));
               int base=-1;
               map<const Option*,bool> rationalTests;
               auto limit=fix(l,r,a).B;
               map<int,vector<Selections::Group>> good;
               for(auto&b:Q){
                  if(!partial120::Half::le(b.sq,limit))continue;
                  bool disjoint=true;for(auto z:b.A)if(z->t[2])disjoint=false;
                  bool ok=true;
                  if(disjoint)for(auto z:b.A){
                     auto[t,fresh]=rationalTests.try_emplace(z,false);
                     if(fresh)t->second=rational(row,l,z->x);
                     if(!t->second)ok=false;
                  }
                  if(!ok)continue;
                  bool norm=special;
                  if(norm)for(auto z:b.A)if(!coord120::normalized(*z))norm=false;
                  if(norm&&codes.empty())continue;
                  int bits=4;
                  if(norm&&l==3){
                      auto u=b.A[0],v=b.A[1];
                      if(base<0)base=tables.id(row,0,0);
                      int i=tables.id(u->x,u->t[2],u->t[4]);
                      int k=tables.id(v->x,v->t[2],v->t[4]);
                      auto&matches=tables.solve(base,i,k);
                      if(matches.empty())continue;
                      if(disjoint&&p[0][4]==4){
                         bits=0;
                         for(auto [x,y]:matches)bits|=x==13&&y==13?1:((x==4&&y==13)||(x==13&&y==4))?2:4;
                      }
                  }
                  good[bits].push_back(b);
               }
               for(auto&[bit,options]:good){
                  prior[j]|=bit;
                  if((keep[j]&bit)==bit)continue;
                  S.chosen0.swap(options);
                  if(H.check(r,a,w)==2)keep[j]|=bit;
                  S.chosen0.swap(options);
               }
            }
         }
      }
   }
   for(int j=0;j<int(lifts.size());j++)if(old[j]){
      auto&r=L.at(lifts[j].pos-1);auto&c=report[mode(r)];
      if(prior[j])++c[3];
      if(keep[j])++c[4];
      if(keep[j]&2)++c[5];
      if(keep[j]&4)++c[6];
   }
   cout<<"Adjoint "<<C.E.size()<<" "<<groups.size()<<endl;
   for(auto&[l,r]:report){
      cout<<"Companion "<<l;for(int x:r)cout<<" "<<x;cout<<endl;
   }
   ofstream o(dst,ios::binary);assert(o);
   int n=0,alone=0;set<int> pos,ids;set<Basis>E;
   for(int j=0;j<int(lifts.size());j++){
      if(old[j]&&!keep[j])continue;
      assert(keep[j]==0||keep[j]==3);
      ++n;alone+=old[j]==4;
      auto&a=lifts[j];a.write(o);
      auto&r=L.at(a.pos-1);
      pos.insert(a.pos);ids.insert(r.id);E.insert(r.E);
   }
   o.close();assert(o);
   cout<<"Second "<<n<<" "<<alone<<" "<<pos.size()<<" "<<ids.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTILOSSADJ_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);lossadj120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
