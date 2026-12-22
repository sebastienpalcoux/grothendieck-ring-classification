// Classes of the smaller groups in the further pairs, at valuation seven.
// C++17 with assertions. Supply the catalog of octmultisplit, signed lifts
// and flags of octmultipairrows, a text path and a shape-bits path.
#define OCTMULTIWEIGHTS_INCLUDE
#include "octmultiweights.cc"
namespace pairtags120{
using namespace weights120;
using tag120::Join;
using dual120::Shape;
using mirror120::Profile;
using mirror120::Lists;
using mirror120::Key;
using mirror120::Part;
vector<Shape> steps(int h){
   int s=(h==3?6:h==9?7:3)*32;
   return {{6,6,s+6},{h==10?38:70,s+6},{h==9?166:h==10?70:134,s+6},
          {s+4,s+4},{s+4,s+8},{s+4,s+12},{s+6,s+6},
          {s+8,s+8},{s+8,s+12},{s+12,s+12},{s,s},{s,s+4},{s,s+8},{s,s+12}};
}
bool accepted(int i,int j,const array<int,3>&x){
   for(int l:{i,j}){
       bool u=(x[0]&7)==l,v=(x[1]&7)==l;
       if(u!=v)return false;
       if(x[2]>=0&&(x[2]&7)==l&&!u)return false;
   }
   return true;
}
struct Batch:Join{
   int ind=-1;bool miss=true;
   Batch(const Basis&E,int h):Join(E,h){
      induction(W).each([&](F z){
         if(!six120::C.good(z,0,true))return false;
         auto [m,w]=*second120::profile(z,0,true);
         if(m==107&&mododd(act(6,w)-w,3)!=F{})miss=false;
         assert(ind<0||ind==m);ind=m;return false;
      });
      assert(!targets.empty()&&((ind==107&&h==3)||ind==0));
   }
   void insert(Answers&R,int a,int b,int c=-1){
      if(ind==0){
        if(i==2&&!((a|b|max(0,c))&8))return;
        if((i==3||j==3)&&((a&b)&16)&&(c<0||(c&16)))return;
      }
      assert((a&7)&&(b&7)&&(c<0||(c&7)));
      if(accepted(i,j,{a,b,c}))R.insert({a,b,c});
   }
   const Answers& answers(const Shape&t){
      auto[it,fresh]=res.try_emplace(t);
      auto&out=it->second;if(!fresh)return out;
      if(t.size()==3){
         assert(t[0]==6&&t[1]==6&&t[2]%32==6);
         const auto&X=entries(6,64);const auto&Y=entries(t[2],64);
         for(auto&u:targets)for(auto&[a,A]:X)for(auto&[b,B]:X){
            auto z=Y.find(u.subtract(a,64).subtract(b,64));
            if(z==Y.end())continue;
            for(int s:A)for(int v:B)for(int w:z->second)if(s<=v)insert(out,s,v,w);
         }
      }else{
         assert(t.size()==2);
         int q=t[0]%32&&t[1]%32?64:32;
         const auto&X=entries(t[0],q);const auto&Y=entries(t[1],q);
         for(auto&u:targets)for(auto&[a,A]:X){
            auto z=Y.find(u.subtract(a,q));if(z==Y.end())continue;
            for(int s:A)for(int v:z->second)insert(out,s,v);
         }
      }
      return out;
   }
};
bool canverify(const Basis&O,const LowRecord&r,int i,int j){
   System B;B.parity(O,Basis{});B.known(r.p);
   System::Row u{};u[14+indexof(i)]=1;u[14+indexof(j)]=U(-1);B.T.add(u);
   System::Row w{};w[14+indexof(i)]=System::m/64;return !B.T.add(w);
}
bool repeated_group(Batch&S,const Shape&t,int code){
   if(t.size()!=2||t[0]!=t[1])return false;
   int q=t[0]%32?64:32;
   const auto&A=S.entries(t[0],q);
   for(auto&v:S.targets)for(auto&[a,X]:A)if(X.count(code)){
      auto z=v.subtract(a,q);if(!(z<a)&&!(a<z))return true;
   }
   return false;
}
void run(const char*src,const char*data,const char*flags,const char*text,const char*stream){
 low120::init();
 second120::normalizer=prod(global120::generators[4],global120::generators[4]);
 auto L=catalog(src);
 ifstream f(data,ios::binary),g(flags,ios::binary);
 assert(f&&g);
 auto O=basefour::orders(5,0);
 vector<Signed> signedrows;
 vector<int> numbers;
 Signed a;map<int,map<F,int>>T;
 while(a.read(f)){
   int k=g.get();assert(k>0&&k<48);
   signedrows.push_back(a);numbers.push_back(k);
   if(k&1)T[a.pos][column(L.at(a.pos-1),a)]++;
 }
 assert(f.eof()&&g.get()==-1&&signedrows.size()==245754);
 ofstream out(text),ret(stream,ios::binary);assert(out&&ret);
 map<F,int> counts;
 map<pair<Basis,int>,Batch> M;
 map<int,map<F,int>> table;
 int lines=0,total=0;
 for(auto&[p,X]:T){
   auto&r=L.at(p-1);int h=pairmask(r);
   set<F> exp;for(auto&[x,w]:X)exp.insert(x);
   Lists l(h,r,O.at(r.id),exp,false);
   auto&S=M.try_emplace({r.E,h},r.E,h).first->second;
   bool plus=canverify(O.at(r.id),r,S.i,S.j);
   auto Z=steps(h);map<Profile,int>P;int all=0;
   for(auto&[v,dummy]:l.tests){
      int&b=P[v];
      for(auto&s:dual120::local(l,v))if(!S.answers(s).empty()){
         int k=find(Z.begin(),Z.end(),s)-Z.begin();assert(k<14);
         b|=1<<k;
      }
      all|=b;
   }
   for(auto&[x,w]:X){
      int b=P.at(Profile(r,S.i,S.j,x));table[p][x]=b;
      counts[{h,S.ind,plus,bool(b)}]+=w;total+=w;
   }
   for(int k=0;k<14;k++)if(all>>k&1){
      auto&t=Z.at(k);
      out<<p<<" "<<h<<" "<<k<<" "<<S.ind<<" "<<(plus&&k<10)
         <<" "<<(S.miss&&S.ind==107&&k>=3);
      for(auto z:S.answers(t)){
         bool same=z[0]==z[1]&&repeated_group(S,t,z[0]);
         if(h==10)assert(k==0&&z[0]==7&&z[1]==7&&z[2]==23);
         for(int i:z)out<<" "<<i;
         out<<" "<<same;
      }
      out<<"\n";lines++;
   }
 }
 for(int i=0;i<int(numbers.size());i++){
    auto&s=signedrows[i];int k=0;
    if(numbers[i]&1)k=table.at(s.pos).at(column(L.at(s.pos-1),s));
    ret.put(char(k&255));ret.put(char(k>>8));
 }
 out.close();ret.close();assert(out&&ret);
 cout<<"Further "<<T.size()<<" "<<M.size()<<" "<<lines<<" "<<total<<endl;
 for(auto&[q,n]:counts)cout<<"Match "<<q[0]<<" "<<q[1]<<" "<<q[2]<<" "<<q[3]<<" "<<n<<endl;
}
}
#ifndef OCTMULTIPAIRTAGS_INCLUDE
int main(int argc,char**argv){
   assert(argc==6);pairtags120::run(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
