// The modes of conductor 8 and 120, with quarter masses.
// C++17 with assertions. Arguments: catalog, input, output.
#define OCTMULTISEVENBITS_INCLUDE
#include "octmultisevenbits.cc"
namespace sevenpeak120 {
using namespace sevencontact120;

// The primitive span for the two modes, in binary order 2,7.
void span(const Basis&E,const Basis&O){
   int V=1;
   auto add=[&](F z,int d){
      auto y=radical(z);int t=0;
      for(int i:{4,7}){
         assert(y[i]%(8<<d)==0);
         t=2*t+rem2(y[i]/(8<<d),2);
      }
      int w=V;for(int i=0;i<4;i++)if(w>>i&1)V|=1<<(i^t);
   };
   for(auto z:E)add(z,0);
   for(auto z:O)for(int i=0;i<=5;i++){
       add(z,i);
       z=times2(z,z,4096);
   }
   assert(V==15);
}

struct Check{
   Restrict R;
   map<pair<int,Basis>,Low> systems;
   map<int,Signature> sections;
   map<int,Uniform> spaces;
   set<tuple<int,int,F,F,bool>> done;
   ll raw=0,extra=0;

   void test(const Basis&E,int e,const Traits&t,Low u,bool special){
       t.tighten(u);
       for(int i=2;i<=5;i++)assert(exact(u,1<<i)>=5);
       for(int i=0;i<8;i++)assert(PS::sval(t.C[i]-t.C[0]*U(sign(4,i)))>=6);
       // Both z_2 and z_7 are multiples of 32 on all P-rows.
       for(int i:{9,12}){
          System::Row row{};row[i]=u.m>>5;
          auto Q=u.T;assert(!Q.add(row));
       }
       XList B(t,2);B.generate(u);
       auto&Y=B.rows;
       auto&C=sections.try_emplace(e,E).first->second;
       vector<array<int,2>> m;
       int k=0;
       for(auto&d:Y){
           if(!frob(d,t))continue;
           if(!special&&d.n&&(d.t[5]%2))continue;
           auto h=C.test(d,t);
           if(!h[0])continue;
           assert(d.n%4==0&&d.s*d.t[2]*d.t[2]>=2);
           assert(__builtin_popcount(unsigned(d.mask))>=2);
           // No contact requirement. Every group may start the matching.
           m.push_back({h[0],h[0]});
           Y[k++]=d;
       }
       Y.resize(k);
       Select T(t,B,m);
       optional<Linear<32>> X;
       auto&U=spaces.try_emplace(e,E).first->second;
       bool ok=T.search([&](const Path&v){
           ++raw;
           if(!X)X.emplace(U,t,B);
           return X->ok(v);
       });
       extra+=T.visits;
       assert(T.complete&&!ok);
   }
   void run(const char*prefix,const char*source,const char*dest){
       low120::init();
       second120::normalizer=prod(global120::generators[4],global120::generators[4]);
       auto L=catalog(prefix);auto O=basefour::orders(5,0);
       ifstream f(source,ios::binary);ofstream out(dest,ios::binary);
       assert(f&&out);Signed a;
       int n=0,kept=0,count=0,small=0,high[2]{};
       while(a.read(f)){
          ++n;
          auto&r=L.at(a.pos-1);auto&p=r.p;F b=mass(r);
          if(!p[0]&&!p[1]&&!p[2]&&b[2]==24&&!b[3]&&!b[4]){
             ++count;
             assert((b[5]==8||b[5]==24)&&!p[7]);
             assert(a.xy[2]==0&&a.xy[8]==-16);
             assert(!a.xy[11]||abs(a.xy[11])==(b[5]==8?8:16));
             Traits t(r,a,3);
             assert(bmin(b)==3);
             int e=R.get(r,a,t.h,3);assert(e>=0);
             auto E=R.E[e];
             auto[it,fresh]=systems.try_emplace(make_pair(r.id,E));
             if(fresh)it->second.parity(O.at(r.id),E);
             auto u=it->second;u.known(p);impose(u,b,a);
             if(exact(u,60)<6)assert(R.get(r,a,t.h,4)<0);
             bool special=b[5]==8&&a.xy[11];
             if(done.emplace(a.pos,e,t.X,signs(b,a),special).second){
                 span(E,O.at(r.id));test(E,e,t,u,special);
             }
             if(special){++small;continue;}
             if(p[8]==-4096){++high[b[5]==24];continue;}
          }
          a.write(out);++kept;
       }
       out.close();assert(out&&f.eof()&&n==8074);
       cout<<"Pairs "<<count<<" systems "<<done.size()<<" matches "<<raw<<" visits "<<extra<<endl;
       cout<<"Removed "<<small<<" "<<high[0]<<" "<<high[1]<<" remain "<<kept<<endl;
   }
};
}

#ifndef OCTMULTISEVENPEAK_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);
    sevenpeak120::Check test;
    test.run(argv[1],argv[2],argv[3]);
    return 0;
}
#endif
