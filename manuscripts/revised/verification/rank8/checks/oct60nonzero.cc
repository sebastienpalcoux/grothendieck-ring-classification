// Class 1670, missing phase-one masses outside order 6.
#define OCT60_RES_EXTRA
#include "oct60res.cc"
int main(){
    using namespace res1670;
    seven60::init();
    int j=0;
    for(auto& [H,codes]:orders)if(index2(H)==16){
       if(set<int>{4,5,11,45,59,65}.count(j)){
          auto c=solve_order(j,H,true);
          cout<<j;for(int n:c)cout<<" "<<n;cout<<endl;
       }
       ++j;
    }
    assert(j==73);
}
