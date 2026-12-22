// The last four lists at (2,3). Input: projection catalog and the
// 60 signed records on projection 12804. Compile as C++17 with assertions.
#define OCTMULTIPAIRGLOBAL_INCLUDE
#include "octmultipairglobal.cc"

namespace paircodes120 {
using namespace pairglobal120;
using pairglobal120::combine;
using pairglobal120::order;
using Key=array<int,24>;

Key add(Key a,const Key&b,int m=1){
   for(int i=0;i<24;i++)a[i]=(a[i]+m*b[i])&63;
   return a;
}
// Each ratio is taken at the same lift before applying the translates.
Key moment(int s,F z){
   Key t{};F u=power(z,383,64);
   assert(times2(z,u,64)==::one);
   int j=0;
   for(int h:{1,4}){
      F f=residue(times2(act(h,z),u,64)-sign(4,h)*::one,64);
      assert(!bit(f));
      for(int g=0;g<s;g+=2){
         F b=residue(act(g,f),64);
         for(int i=0;i<8;i++)t[j+i]+=b[i]*((h==4&&i<4)?2:1);
         int l=j+8;
         for(int k:{0,1,4,5}){
            int a=b[k]+b[k+2];
            t[l++]+=a*a/2;
         }
      }
      j+=12;
   }
   return add({},t);
}
// The four coefficients in the order 1, sqrt(3), sqrt(2), sqrt(6)
// modulo the radical at five, normalized projectively.
F head5(F z,int m){
    if(m&2)return {};
    auto&t=six120::C.masks[m];
    F iz=normal(mul(z,t.inv,16),16);
    auto&u=six120::C.H.at(pack4(iz));assert(u.size()==1);
    F h=normalodd(prod(u.front().second,t.b),5);
    F b=mododd(radical(h),5);
    for(int i:{1,3,5,7})b[i]=0;
    for(int x:b)if(x)return mododd(x*x*x*b,5);
    assert(false);return {};
}
struct Info{
   Key m;
   int u,v,c,l;
   F five;
   auto key()const{return tie(m,u,v,c,l,five);}
   bool operator<(const Info&o)const{return key()<o.key();}
};
using Row=set<Info>;
struct List{
  map<array<int,2>,Row>A;
  int counts[4]{};
  void fill(Basis W,int s){
    int mask=s==4?60:254;
    auto r=kernel(W,mask);
    assert(r.size()>=2);for(int i=0;i<4;i++)cut(r);
    auto scale=half(power(rho,4,32));
    Slice(r,4).each([&](F z){
       z=times2(z,scale,16);
       if(bit(z)!=1||!six120::C.good(z,0,false))return false;
       auto p=second120::profile(z,0,false);assert(p);
       int c=p->first,k=signature(c);assert(k&&(mask>>k&1));
       if(s==4&&k<4)return false;
       assert(k!=0);
       int d=k==2||k==3?2:1;
       auto b=radical(z);
       Key v=add({},moment(s,z),d);
       A[{s,min(k,4)}].insert({v,order(2*s*d*b[4]),order(2*s*d*b[6]),
                               c,leading2(c,p->second),head5(z,c)});
       return false;
    });
  }
  void solve(int k,int s){
    auto&X=A.at({8,k});auto&Y=A.at({8,1});auto&Z=A.at({s,4});
    int ok=0;
    set<tuple<int,int,int,F,F,F>>pass;
    Row extra;
    if(s==4)extra=Z;
    else extra.insert({Key{},128,128,0,0,F{}});
    map<Key,vector<pair<Info,Info>>> left;
    for(auto&x:X)for(auto&y:Y)left[add(x.m,y.m)].emplace_back(x,y);
    for(auto&z:Z)for(auto&w:extra){
       if(s==4&&w<z)continue;
       auto it=left.find(add({},add(z.m,w.m),-1));if(it==left.end())continue;
       for(auto&[x,y]:it->second){
          if(!(x.l||y.l||z.l||w.l))continue;
          auto valid=[](int a,int b,int c,int d){return combine(combine(a,b),combine(c,d))<256;};
          if(!valid(x.u,y.u,z.u,w.u)||!valid(x.v,y.v,z.v,w.v))continue;
          ++ok;
          pass.insert({x.c,y.c,z.c,x.five,y.five,z.five});
          if(s==4)pass.insert({x.c,y.c,w.c,x.five,y.five,w.five});
       }
    }
    cout<<"Test "<<k<<" "<<s<<" "<<X.size()<<" "<<Y.size()<<" "<<Z.size()<<" "<<ok<<endl;
    assert(ok>0);
    for(auto&[i,j,l,f,g,h]:pass){
       assert(i==(k==2?273:272)&&j==106&&l==105);
       assert(signature(i)==k&&signature(j)==1&&signature(l)==4);
       assert(g==F{});
       if(k==2)assert(f[0]==1&&f[2]==0&&f[4]==0&&(f[6]==2||f[6]==3));
       else assert(f[0]==0&&f[2]==1&&(f[4]==1||f[4]==4)&&f[6]==0);
       assert(h==basis[4]||(s==8&&h==basis[2]));
    }
  }
};
void verify(char**v){
   pairsieve120::init();auto L=catalog(v[1]);ifstream f(v[2],ios::binary);Signed a;
   Clip c;int total=0;
   while(a.read(f)){
      assert(a.pos==12804&&abs(a.xy[3])<=16);
      int e=c.tighten(L.at(a.pos-1),a,other_label(3));assert(e==0);++total;
   }
   assert(f.eof()&&total==60);
   auto W=doubled(c.E.at(0));
   int count=0;
   induction(W).each([&](F z){
      z=residue(z,16);if(!six120::C.good(z,0,true))return false;
      auto p=second120::profile(z,0,true);assert(p&&p->first==0);
      assert(head5(z,0)==basis[6]);++count;
      return false;
   });
   assert(count>0);
   List B;
   for(int s:{4,8})B.fill(W,s);
   for(int k:{2,3})for(int s:{4,8})B.solve(k,s);
}
}
int main(int argc,char**v){assert(argc==3);paircodes120::verify(v);}
