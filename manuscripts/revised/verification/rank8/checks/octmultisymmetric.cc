// The last two parts of the common support at dyadic valuation seven.
// C++17 with assertions enabled. Inputs are the catalog from octmultisplit
// and the two binary files from octmulticode.
#define OCTMULTIMIRROR_INCLUDE
#include "octmultimirror.cc"

namespace symmetric120 {
using namespace mirror120;
using mirror120::Profile;
using mirror120::Value;
using mirror120::Weight;
using mirror120::Lists;
using mirror120::bits;
using mirror120::Key;

// The four entries of each row are stored after addition of four.
// Test the same target on every row, then symmetry of the 4-by-4 matrix.
bool compatible(const Profile&p,const array<Value,4>&rows){
   static const Weight W;
   vector<array<int,4>> allowed;
   for(auto&s:W.r){
      bool ok=true;
      for(int g=0;g<35;g++){
         U a=0;
         for(int j=0;j<4;j++)a+=(rows[j][g]*U(s[j]))&bits;
         if((a&bits)!=((p.aim[g]+4*p.t.v[g])&bits)){ok=false;break;}
      }
      if(ok)allowed.push_back(s);
   }
   for(auto&a:allowed)for(auto&b:allowed)if(a[1]==b[0])
   for(auto&c:allowed)if(a[2]==c[0]&&b[2]==c[1])
   for(auto&d:allowed)if(a[3]==d[0]&&b[3]==d[1]&&c[3]==d[2])
      return true;
   return false;
}
int four(const LowRecord&r,const Basis&O,const set<F>&X){
   Lists l(3,r,O,X);
   for(auto&[p,t]:l.tests)for(auto&[m,A]:l.half){
      Key n=p.t.minus(m);if(n<m)continue;
      auto b=l.half.find(n);if(b==l.half.end())continue;
      for(auto&x:A)if(x.h==6&&p.ok(x.x))
      for(auto&y:b->second)if(y.h==6&&p.ok(x.x+y.x)){
          assert(!compatible(p,{x.block.row[0],x.block.row[1],
                                y.block.row[0],y.block.row[1]}));
      }
   }
   return int(l.tests.size());
}
void eight(const LowRecord&r,const Basis&O){
   constexpr int profile[14]={0,0,0,16,0,0,16,0,-2,24,-8,-16,16,0};
   for(int i=0;i<14;i++)assert(r.p[i]==2048*profile[i]);
   System B;B.parity(O,r.E);B.known(r.p);
   System::Row v{};
   v[14]=System::m/64;
   assert(!B.T.add(v));
}
void run(const char*catalog_file,const char*signed_file,const char*support_file,
         const char*out){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto O=basefour::orders(5,0);
   auto L=catalog(catalog_file);
   map<int,set<F>> seen;
   ifstream src(signed_file,ios::binary),flags(support_file,ios::binary);
   ofstream dst(out,ios::binary);assert(src&&flags&&dst);
   Signed a;
   set<int> pr,orders;
   set<Basis> lattices;
   int n4=0,n8=0,left=0;
   while(a.read(src)){
      int f=flags.get();
      auto&r=L.at(a.pos-1);
      if(f){
         int m=pairmask(r);
         if(f==5){assert(m==3);++n4;}
         else{assert(f==8&&m==9);++n8;}
         seen[a.pos].insert(column(r,a));
      }else{
         pr.insert(a.pos);orders.insert(r.id);lattices.insert(r.E);
         a.write(dst);++left;
      }
   }
   dst.close();assert(dst&&src.eof()&&flags.get()<0&&flags.eof());
   assert(n4==11568&&n8==560&&left==2616743);
   int p4=0,p8=0,k=0,c=0;
   for(auto&[pos,X]:seen){
      auto&r=L.at(pos-1);
      if(pairmask(r)==3){
         ++p4;k+=int(X.size());c+=four(r,O.at(r.id),X);
      }else{
         ++p8;eight(r,O.at(r.id));
      }
   }
   cout<<"Symmetry "<<p4<<" "<<k<<" "<<c<<" "<<p8<<endl;
   cout<<"Left "<<pr.size()<<" "<<orders.size()<<" "<<lattices.size()
       <<" "<<left<<endl;
}
}
#ifndef OCTMULTISYMMETRIC_INCLUDE
int main(int argc,char**argv){
   assert(argc==5);
   symmetric120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
