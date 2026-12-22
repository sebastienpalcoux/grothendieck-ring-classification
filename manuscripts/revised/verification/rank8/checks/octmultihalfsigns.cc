// A stronger central dimension condition in the nonintegral case.
// C++17, assertions enabled. Inputs projection catalog, exceptional
// stream and its flags. Outputs the companion-seven lifts and flags.
#define OCTMULTIEXCEPTION_INCLUDE
#include "octmultiexception.cc"
namespace halfsign120{
using namespace adj120;
bool divisible(const System&u,int i,int m){
    auto a=u.T;System::Row r{};r[i]=System::m/m;
    return !a.add(r);
}
Lattice cut2(const Basis&E){
    auto n=split120::recover(E);
    for(int i=0;i<8;i++){
       F t{};
       for(int j=0;j<8;j++)t[j]=2*(basis[j]-act(2,basis[j]))[i];
       n.add(t);
    }
    auto R=split120::orth(n);
    assert(split120::RP::closed(R));return R;
}
struct Lists{
   vector<LowRecord>L;
   vector<Basis>O;
   Clip C;
   vector<Signed>lifts;
   vector<int>idx;
   Lists(const char*catalogue,const char*file,const char*flags){
      low120::init();
      second120::normalizer=prod(global120::generators[4],global120::generators[4]);
      L=catalog(catalogue);O=basefour::orders(5,0);
      ifstream f(file,ios::binary),m(flags,ios::binary);assert(f&&m);
      Signed a;
      while(a.read(f)){
         int b=m.get();assert(b==4||b==19);
         if(b!=4)continue;
         auto&r=L.at(a.pos-1);
         assert(other(r.p)==7&&r.p[12]==D/2&&!r.p[13]);
         idx.push_back(C.tighten(r,a,7));lifts.push_back(a);
      }
      assert(f.eof()&&m.get()<0&&lifts.size()==920);
   }
   bool tighter(int j,const Lattice&R,Basis&value)const{
       auto&a=lifts.at(j);auto&r=L.at(a.pos-1);
       auto z=split120::column(r,a,0),y=split120::column(r,a,1);
       auto L0=split120::scale(R,z,32);
       if(!L0.contains(y))return false;
       for(int g=0;g<8;g++)if(!L0.contains(act(g,z)))return false;
       value=split120::dual(L0);return true;
   }
};
void run(const char*catalogue,const char*file,const char*flags,const char*dest,const char*side){
   Lists W(catalogue,file,flags);
   map<pair<int,int>,System>cache;
   map<int,Lattice>restr;
   map<int,int>counts;
   set<int>proj,orders;
   set<Basis>fin;
   ofstream o(dest,ios::binary),m(side,ios::binary);assert(o&&m);
   for(int j=0;j<int(W.lifts.size());j++){
      auto&a=W.lifts[j];auto&r=W.L.at(a.pos-1);auto&p=r.p;
      int e=W.idx[j];auto&E=W.C.E.at(e);
      auto[it,b]=cache.try_emplace(make_pair(e,r.id));
      if(b){
         it->second.parity(W.O.at(r.id),E);
         assert(Check(E).allowed>>7&1);
      }
      auto u=it->second;u.known(p);
      int k=0;
      if(!u.divisible(64)){
         assert(p[9]==D&&divisible(u,14,64));
         for(int i:{7,9,12,16,19})assert(divisible(u,i,32));
         if(!restr.count(e))restr.emplace(e,cut2(E));
         Basis B;
         if(W.tighter(j,restr.at(e),B)){
            k=2;proj.insert(a.pos);orders.insert(r.id);fin.insert(B);
         }else k=1;
      }
      counts[k]++;a.write(o);m.put(k==2?3:1);
   }
   o.close();m.close();assert(o&&m);
   for(auto [k,n]:counts)cout<<"Half "<<k<<" "<<n<<endl;
   cout<<"Systems "<<orders.size()<<" "<<proj.size()<<" "<<fin.size()<<endl;
}
}
#ifndef OCTMULTIHALFSIGNS_INCLUDE
int main(int n,char**v){
   assert(n==6);halfsign120::run(v[1],v[2],v[3],v[4],v[5]);
}
#endif
