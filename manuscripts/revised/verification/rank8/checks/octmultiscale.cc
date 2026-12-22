// Arithmetic on the projection of each common support of valuation seven.
// C++17 with assertions. Input the octmultisplit projections and the
// remaining signature combinations from octmultiweights.
#define OCTMULTIWEIGHTS_INCLUDE
#include "octmultiweights.cc"
#include <sstream>
namespace scale120 {
using namespace weights120;
void run(const char*catalog_file,const char*choices){
   low120::init();second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(catalog_file);ifstream in(choices);assert(in);
   set<Basis>E;set<int> pos;
   for(string row;getline(in,row);){
       int p;istringstream s(row);assert(s>>p);
       E.insert(L.at(p-1).E);pos.insert(p);
   }
   assert(in.eof());
   int reps=0;
   for(auto&e:E){
      int t=0;
      induction(doubled(e)).each([&](F z){
         if(six120::C.good(z,0,true)){
            auto q=second120::profile(z,0,true);
            assert(q&&q->first==0);++t;
         }
         return false;
      });
      assert(t);reps+=t;
   }
   cout<<"Scale "<<pos.size()<<" "<<E.size()<<" "<<reps<<endl;
}
}
#ifndef OCTMULTISCALE_INCLUDE
int main(int argc,char**argv){
    assert(argc==3);scale120::run(argv[1],argv[2]);
}
#endif
