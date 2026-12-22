// Positive indicators at conductor sixty. Input as for oct60wide.cc.
#define OCT60_WIDE_EXTRA
#include "oct60wide.cc"
int main(){
    wide::init();
    int j=0;
    for(const auto& [H,codes]:orders)if(index2(H)==16){
        if(gain::test_order(H)==4)continue;
        int u=j++;
        transfer::Span<8,16> B;
        for(auto a:H)B.member(2*a,true);
        wjoint::Vacuum v(H);
        int good=0;
        for(auto q:v.q){
            F b=inverse(q);
            bool ok=true;
            for(auto&g:G)if(!B.member(expand(q,g)*b-one))ok=false;
            good+=ok;
        }
        if(!good)continue;
        int c=fixed60::classes(gain::sum_order(H),false);
        assert(c==0||c==1);
        cout<<u<<" "<<c<<" "<<v.q.size()<<" "<<good<<endl;
    }
    assert(j==75);
}
