// Two pieces of the Weyl column at conductor eight.
// C++17 with assertions. Arguments: catalog, input, output.
#define OCTMULTISEVENHIGH_INCLUDE
#include "octmultisevenhigh.cc"
namespace sevenpieces120 {
using namespace sevencontact120;
// Partial off-induction x_2 supports. For the last pass set
// x_2=0, remove two groups of four from the other budgets, and
// require ratios equal to 1 or i according as h<4 or h>=4.
struct Columns{
  static constexpr U m=System::m;
  const Traits&t;
  Tri<21> T{m};
  int s=0,mask=0;
  F x{},lim{};
  bool last=false;
  ll count[3]{};
  Columns(const Traits&t):t(t){}
  void gen(Low u,bool absent){
    last=absent;
    u.vanish(16);
    if(last){u.vanish(19);u.vanish(2);}
    for(int h=0;h<8;h++){
        int a=0;
        for(int k=1;k<8;k++)if(sign(k^2,h)>0)a|=1<<k;
        begin(u,h?4:8,a);
    }
    begin(u,2,4);
    for(int k=1;k<8;k++)begin(u,k==2?1:2,4|(1<<k));
  }
  void begin(Low u,int size,int allowed){
    s=size;mask=allowed;
    for(int i=0;i<7;i++){
       if(!(mask>>label[i]&1))for(int j=0;j<3;j++)u.vanish(i+7*j);
       int cost=t.xn[i];
       if(last&&i>=2&&i<=5)cost-=2048;
       else if(!last&&i==2)cost--;
       assert(cost>=0);
       lim[i]=isqrt(cost/s);
    }
    Tri<21> B(m);
    for(auto&r:u.T.A){
       System::Row w{};
       for(int i=0;i<21;i++)w[(i+14)%21]=r[i];
       B.add(w);
    }
    B.reduce();T=B;rec(6);
  }
  void rec(int j){
     if(j<0){inspect();return;}
     auto&r=T.A[14+j];U y=0;
     for(int i=j+1;i<7;i++)y-=r[14+i]*x[i];
     y&=m-1;if(y%r[14+j])return;
     int z=y/r[14+j],step=m/r[14+j],d=lim[j];
     for(int v=-d+rem2(z+d,step);v<=d;v+=step){
        x[j]=v;rec(j-1);
     }
  }
  void inspect(){
     if(!last&&x[2]<=0)return;
     auto C=local_row(x);
     int n=PS::sval(C[0]);if(n>=28)return;
     for(auto z:C)if(PS::sval(z)!=n)return;
     bool color=true;
     for(int h=0;h<8;h++){
        Z y=C[0]*(h<4?Z{1}:four120::root[2]);
        if(PS::sval(C[h]-y)<n+4)color=false;
     }
     if(last){assert(!color);return;}
     assert(s*x[2]*x[2]==1024);
     if(!n){
        assert(s==4&&mask==60&&!color);++count[0];
     }else if(s==1){
        assert(n==10&&mask==4&&!color);++count[1];
     }else{
        assert(s==4&&mask==204&&n==10&&color);
        for(int i=2;i<=5;i++)assert(abs(x[i])==16);
        ++count[2];
     }
  }
};

// A unit in the section cut by mask 60 cannot meet induction at three.
void no_unit(Signature&C){
   assert(C.z3==set<int>{162});
   auto A=kernel(C.W,60);assert(A.size()>1);
   Slice(A,0).each([&](F z){
      z=residue(z,16);
      if(six120::C.good(z,0,false))assert(C.code(z,0,false)!=162);
      return false;
   });
}

void run(const char*prefix,const char*source,const char*dest){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(prefix);auto O=basefour::orders(5,0);
   ifstream f(source,ios::binary);ofstream out(dest,ios::binary);
   assert(f&&out);Signed a;
   int n=0,kept=0,count=0;ll rows[3]{};sevencontact120::Check C;
   while(a.read(f)){
      ++n;
      auto&r=L.at(a.pos-1);auto&p=r.p;
      if(!p[0]&&!p[1]&&!p[2]&&p[3]==49152&&!p[4]&&!p[5]&&p[6]==16384){
          ++count;
          array<int,17> z={0,0,0,24,0,0,8,0,-6,28,0,-16,8,8,0,0,0};
          for(int i=0;i<17;i++)assert(p[i]==2048*z[i]);
          assert(a.xy[11]==0);
          C.exclude(O,r,a);
          Traits t(r,a,3);
          int e=C.R.get(r,a,t.h,3);assert(e>=0);
          auto E=C.R.E.at(e);
          Low u=C.systems.at({r.id,E});
          u.known(p);impose(u,t.b,a);
          if(exact(u,60)<6)assert(C.R.get(r,a,t.h,4)<0);
          t.tighten(u);
          Columns Q(t);Q.gen(u,false);Q.gen(u,true);
          for(int i=0;i<3;i++)rows[i]+=Q.count[i];
      }else{a.write(out);++kept;}
   }
   out.close();assert(out&&f.eof()&&n==6806&&count==192);
   assert(C.signs3.size()==C.R.E.size());
   for(auto&v:C.signs3)no_unit(v.second);
   cout<<"Lifts "<<count<<" lattices "<<C.R.E.size()<<" remain "<<kept<<endl;
   cout<<"Rows "<<rows[0]<<" "<<rows[1]<<" "<<rows[2]<<endl;
   cout<<"Systems "<<C.runs[3]<<" "<<C.runs[4]<<" matches "<<C.reaches<<" "<<C.linear<<endl;
}
}
#ifndef OCTMULTISEVENPIECES_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);sevenpieces120::run(argv[1],argv[2],argv[3]);
    return 0;
}
#endif
