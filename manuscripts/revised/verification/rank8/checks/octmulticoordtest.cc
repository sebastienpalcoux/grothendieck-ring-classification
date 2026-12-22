// Coordinate parity of the global to local ratio on two
// groups of four on the first support. C++17, assertions enabled.
// Input the catalog and the second-case file of octmultibalance.
#define OCTMULTIBALANCE_INCLUDE
#include "octmultibalance.cc"
namespace coord120 {
using namespace adj120;
using adj120::Join;

using balance120::value;
using balance120::special;
struct Lists{
   using Word=pair<int,int>;
   using Terms=map<section120::Vec,set<Word>>;
   map<Tag,Terms> lists;
   set<int> target;
   Basis W;
   int l;
   Lists(const Basis&E,int l):W(doubled(E)),l(l){
      induction(W).each([&](F z){
         if(six120::C.good(residue(z,16),0,true)){
             assert(residue(z,2)==::one);
             target.insert(value(8*radical(residue(z,16))[4]));
         }
         return false;
      });
      assert(!target.empty());
   }
   const Terms& get(Tag t){
      auto[it,b]=lists.try_emplace(t);auto&R=it->second;if(!b)return R;
      int n=t[4];assert(t[0]==4&&t[1]==1&&(n==4||n==8));
      auto L=kernel(W,section120::mask(t));
      for(int i=0;i<n;i++)cut(L);
      F scale=power(rho,n,128);
      for(auto v:basis)assert(!(64*radical(times2(v,scale,128))[4]%128));
      Slice S(L,n);
      S.each([&](F z){
         auto&v=find_entry(z,n,16);if(!v.good)return false;
         F a=times2(residue(z,16),scale,128);
         int j=value(4*radical(a)[4]);
         int m=1<<(n/4);
         for(int&x:a){assert(!(x%m));x/=m;}
         if(residue(a,2)!=::one)return false;
         auto p=second120::profile(a,0,false);assert(p);
         int g=six120::C.masks[p->first].sig;
         if(g&1)g^=255;
         int k=0;
         for(int r=1;r<8;r++){
            int w=0;for(int i=1;i<8;i++)if(sign(i,r)<0)w|=1<<i;
            if(g==w)k=r;
         }
         R[v.values(t,l)].emplace(j,k+8*v.leading+16*((p->first>>1)&1));
         return false;
      });
      return R;
   }
   bool match(int a,int b)const{
       for(int t:target){
           int m=min({a,b,t});
           if(m==128||(a==m)+(b==m)+(t==m)==2)return true;
       }
       return false;
   }
   set<Word> solve(Tag a,Tag b){
       set<Word> out;
       auto&A=get(a);auto&B=get(b);
       for(auto&[v,S]:A){
          auto j=B.find(section120::neg(v));if(j==B.end())continue;
          for(auto [r,u]:S)for(auto [s,w]:j->second){
             if(!((u|w)&8)||!match(r,s))continue;
             assert((u&7)&&(w&7));
             if(((u&7)==2)!=((w&7)==2))continue;
             out.emplace(u,w);
          }
       }
       return out;
   }
};

bool normalized(const Option&z){
    auto a=local_row(z.x);
    int n=z.t[4];assert(n==4||n==8);
    return (a[0].divide(n/4)-Z{1}).div(2);
}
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
      lifts.push_back(a);keep.push_back(16);
   }
   assert(f.eof()&&lifts.size()==106438);
   map<Basis,Check> allowed;
   map<pair<int,Basis>,GlobalLists> bank;
   map<int,array<int,9>> report;
   map<pair<int,Basis>,Lists> global;
   ofstream info(string(dst)+".txt");assert(info);
   int serial=0;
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

      auto&lists=global.try_emplace(make_pair(l,E),E,l).first->second;

      map<Plan,vector<Selections::Group>> subsets;
      for(auto&b:S.chosen0){
         Plan p;for(auto z:b.A)p.push_back(z->t);
         if(!special(l,p)||!normalized(*b.A[0])||!normalized(*b.A[1]))p.clear();
         subsets[p].push_back(b);
      }
      S.chosen0.clear();
      for(int j:J){
          auto&a=lifts[j];auto&v=L.at(a.pos-1);
          auto c=local_row(mirror120::column(v,a));
          assert((c[0]-Z{1}).div(2));
      }
      map<int,int> flags;
      for(auto&[p,b]:subsets){
         set<Lists::Word> codes;
         if(!p.empty()){
            codes=lists.solve(p[0],p[1]);if(codes.empty())continue;
         }
         S.chosen0.swap(b);
         vector<int> pass;
         for(int j:J){
            auto&a=lifts[j];auto&v=L.at(a.pos-1);
            auto w=H.goal(v,a,l);assert(!w);
            if(H.check(v,a,w)==2)pass.push_back(j);
         }
         S.chosen0.swap(b);
         if(pass.empty())continue;
         int bit=p.empty()?8:(p[0][2]+p[1][2]?4:p[0][4]==4?2:1);
         info<<++serial<<" "<<l<<" "<<bit<<" "<<p.size();
         for(auto&t:p)for(int z:t)info<<" "<<z;
         info<<" "<<codes.size();
         for(auto[i,k]:codes)info<<" "<<i<<" "<<k;
         info<<" "<<pass.size();
         for(int j:pass){info<<" "<<j;flags[j]|=bit;}
         info<<"\n";
      }
      for(int j:J){
          int w=flags[j];keep[j]=w;
          ++counts[w==0?2:(w&8)?3:(w&4)?4:w==3?5:w==2?6:7];
          if(w&4&&!(w&3))++counts[8];
      }
   }
   info.close();assert(info);
   cout<<"Coordinate "<<C.E.size()<<" "<<groups.size()<<" "<<serial<<endl;
   for(auto&[l,r]:report){
      cout<<"Companion "<<l;for(int x:r)cout<<" "<<x;cout<<endl;
   }
   ofstream mask(string(dst)+".mask",ios::binary);assert(mask);
   ofstream o(dst,ios::binary);assert(o);
   int n=0;set<int> pos,ids;set<Basis>E;
   for(int j=0;j<int(lifts.size());j++)if(keep[j]){
      ++n;auto&a=lifts[j];a.write(o);mask.put(keep[j]);
      auto&r=L.at(a.pos-1);
      pos.insert(a.pos);ids.insert(r.id);E.insert(r.E);
   }
   mask.close();assert(mask);
   o.close();assert(o);
   cout<<"Second "<<n<<" "<<pos.size()<<" "<<ids.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTICOORDTEST_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);coord120::run(argv[1],argv[2],argv[3]);
}
#endif
