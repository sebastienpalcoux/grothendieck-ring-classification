// Just conductor eight at the primitive level. C++17, assertions enabled.
// Input: octmultisection.cc and octmultilift.cc records, in this order.
#include "octmultilossrow.cc"

namespace alone120{
using namespace section120;
using lift120::Signed;
using section120::Vec;

using lossrow120::RowSystem;

struct Angular{
   Line extra;
   Angular():extra(make(),true){}
   static Cut make(){
       constexpr ll x=38571813,y=46965791,t=25036740,h=5000000;
       const ll a[]={4806,7001,12588,9511,6588,16021,14998};
       Coeff A{},B{};
       for(int i=0;i<7;i++){
          A[i]=-a[i]*a[i];B[i]=20000*a[i]-100*h*sign(2,i+1);
       }
       return Cut(x*100,(y-h)*100,t*100,0,A,B);
   }
   void check(const LowRecord&r){
       Spec a{};auto o=slots();a[o[0]]=D;
       for(int i=1;i<18;i++)a[o[i]]=r.p[i-1];
       // h=5, c=1179/10000. The energy is measured in units of 1/S.
       constexpr ll cost=5*1179*(S/10000);
       static_assert(cost==58950000);
       // This form alone works at both endpoints of every interval.
       assert(extra.val(a,2)-denom*cost>extra.high+denom*(99*(S/10000)));
   }
};

// Values on the induction labels for the two shifted families.
// Residues modulo sixteen in the global test suffice for the traces.
void global_test(const Basis&E){
   Check c(E);assert(c.allowed==200);
   int used=0;
   induction(doubled(E)).each([&](F z){
       if(!six120::C.good(z,0,true))return false;
       used++;z=residue(z,16);auto iz=power(z,95,16);
       F f[8]{};
       for(int h=1;h<8;h++){
          f[h]=times2(iz,act(h,z),16)-sign(4,h)*::one;
          assert(residue(f[h],4)==F{});
          assert(tr(f[h])%16==0);
          for(int k=1;k<=h;k++){
             F q=times2(f[h],f[k],128);
             assert(tr(q)%(k==h?32:16)==0);
          }
       }
       return false;
   });
   assert(used);
}

void local_test(F x){
   auto c=local_row(x);
   Mat inv{};
   for(int g=0;g<8;g++)inv[g]=c[g].inv();
   Mat v[8]{};
   for(int h=1;h<8;h++){
      Z s{};
      for(int g=0;g<8;g++){
         Z u=v[h][g]=c[h^g]*inv[g]-four120::root[0]*sign(4,h);
         assert(u.div(4));
         s=s+u;
      }
      assert(s.div(64));
      if(h==1)assert(!(v[h][0]*8-s).div(64));
      for(int k=1;k<=h;k++){
         Z u{};
         for(int g=0;g<8;g++)u=u+v[h][g]*v[k][g];
         assert(u.div(k==h?128:64));
      }
   }
}

int packets(const System&B,GlobalLists&G,int mx){
   // Keep the zero auxiliary u_24 in the common data structure.
   LocalLists A(B,3,mx,false,2);
   if(A.plans.empty())return 1;
   set<Plan> possible;
   for(auto&p:A.plans)if(G.passes(p)){
      assert(p.size()==2&&mx==0);
      for(auto&t:p)assert(t[0]==4&&t[1]==1&&t[2]==0&&t[3]==6&&
                            (t[4]==8||t[4]==12));
      possible.insert(p);
   }
   if(possible.empty())return 2;
   // Recover the local rows in the matched pairs.
   set<Part> parts;
   Coordinates rows;
   section120::Rows group(B,{4,1,0,6,0},3,mx,parts,false,2,&rows);
   bool used=false;
   for(auto&[t,x]:rows)for(auto&[r,y]:rows){
       if(t>r||!possible.count({t,r}))continue;
       if(x[2]+y[2]!=0||x[2]*x[2]+y[2]*y[2]>1024)continue;
       auto a=local(t,3,local_row(x),2);
       auto b=local(r,3,local_row(y),2);
       if(a!=neg(b,2))continue;
       used=true;
       if(!x[1]&&!y[1]){
          assert(!x[4]&&!y[4]);
       }else assert(abs(x[1])==32&&abs(y[1])==32);
   }
   assert(used);
   return 3;
}

void run(const char*projection,const char*signed_file){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto O=basefour::orders(5,0);
    auto R=lift120::records(projection);
    map<int,int> count;
    set<F> verified;
    ifstream f(signed_file,ios::binary);assert(f);Signed s;int n=0;
    while(s.read(f)){
       n++;
       auto&r=R.at(s.pos-1);auto p=r.p;
       if(!p[3]||p[4]||p[5]||p[6])continue;
       assert(p[3]==D/2&&!p[0]&&!p[1]&&!p[2]);
       assert(!p[1]&&(p[7]==0||p[7]==D/16||p[7]==D/8));
       count[s.pos]++;
       auto u=s.restore(r);
       assert(u[B(1)]||u[probe::X(1)]);
       F x{};x[7]=32;
       for(int i=0;i<7;i++){
          int a=u[probe::X(i)];
          assert(!(a%2048));x[i]=a/2048;
       }
       if(verified.insert(x).second)local_test(x);
    }
    assert(f.eof()&&n==5374583);
    Angular bounds;set<array<int,17>> profiles;
    map<pair<int,Basis>,RowSystem> rows;
    map<Basis,GlobalLists> gs;
    array<int,4> sums{};
    array<array<int,4>,3> groups{};
    for(auto[k,w]:count){
       auto&r=R.at(k-1);auto&p=r.p;
       if(profiles.insert(light120::power_data(r)).second)bounds.check(r);
       auto[q,fresh]=gs.try_emplace(r.E,r.E,3,2);
       if(fresh)global_test(r.E);
       auto[h,newrow]=rows.try_emplace(make_pair(r.id,r.E));
       if(newrow)h->second.parity(O.at(r.id),r.E);
       auto B=h->second;
       B.known(p);
       int result=packets(B,q->second,p[10]/2048);
       for(int i=0;i<=result;i++){
          sums[i]+=w;groups[16*p[7]/D][i]+=w;
       }
    }
    assert(profiles.size()==146);
    assert((groups[0]==array<int,4>{494936,494936,76936,69792}));
    assert((groups[1]==array<int,4>{1728,1728,864,816}));
    assert((groups[2]==array<int,4>{7456,7456,4544,4544}));
    cout<<"Alone "<<count.size()<<" "<<verified.size()<<" "<<gs.size();
    for(int x:sums)cout<<" "<<x;
    cout<<endl;
}
}
#ifndef OCTMULTIALONE_INCLUDE
int main(int argc,char**argv){
    assert(argc==3);
    alone120::run(argv[1],argv[2]);
}
#endif
