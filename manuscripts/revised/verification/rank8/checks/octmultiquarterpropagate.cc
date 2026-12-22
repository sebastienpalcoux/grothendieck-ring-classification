// Character congruences on the four quarter columns at conductor 120.
// C++17 with assertions. Arguments: projection list and quarterframe records.
#define OCTMULTITWINS_INCLUDE
#include "octmultitwins.cc"
namespace quarterprop120 {
using namespace twins120;
using twins120::Restrict;
using twins120::Low;
using twins120::Traits;
struct Source {
    vector<LowRecord> L;
    vector<Basis> O;
    vector<Signed> A;
    Restrict R;
    map<pair<int,Basis>,Low>S;
    Source(const char*prefix,const char*src){
        low120::init();
        second120::normalizer=prod(global120::generators[4],global120::generators[4]);
        L=catalog(prefix);O=basefour::orders(5,0);
        ifstream in(src,ios::binary);assert(in);
        Signed a;while(a.read(in))A.push_back(a);
        assert(in.eof()&&A.size()==4576);
    }
    int index(int j,int w){
        auto&a=A.at(j);auto&r=L.at(a.pos-1);
        return R.get(r,a,hm(mass(r)),w);
    }
    Low system(int e,int j){
        auto&a=A.at(j);auto&r=L.at(a.pos-1);
        auto[it,fresh]=S.try_emplace(make_pair(r.id,R.E.at(e)));
        if(fresh)it->second.parity(O.at(r.id),R.E.at(e));
        auto u=it->second;u.known(r.p);impose(u,mass(r),a);return u;
    }
};
void run(const char*prefix,const char*file){
   Source D(prefix,file);map<int,int>K;
   for(int j=0;j<int(D.A.size());j++){
      auto&a=D.A[j];auto&r=D.L.at(a.pos-1);auto b=mass(r);
      assert(b[2]==8&&b[3]==8&&b[4]==8&&(b[5]==8||b[5]==24));
      int w=bmin(b),e=D.index(j,w);assert(e>=0);
      auto u=D.system(e,j);
      // The off-induction rows satisfy sum u_i = 0 modulo 64.
      edge120::System::Row z{};
      for(int i=2;i<6;i++)z[14+i]=8192/64;
      assert(!u.T.add(z));
      Traits t(r,a,w);
      for(int g=0;g<8;g++){
          assert(PS::sval(t.C[g])==0);
          assert(PS::sval(t.C[g]-t.C[g^2])>=6);
      }
      K[b[5]/8]++;
   }
   for(auto [m,n]:K)cout<<"Multiplicity "<<m<<" "<<n<<endl;
}
}
#ifndef OCTMULTIQUARTERPROPAGATE_INCLUDE
int main(int n,char**v){
    assert(n==3);quarterprop120::run(v[1],v[2]);
}
#endif
