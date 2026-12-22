// A common residue for the fourth rotation and the odd inverse.
#define OCT60_REALPAIR_EXTRA
#include "oct60realpair.cc"
namespace squaremix1791 {
using namespace twosupport1791;
void residue_test(F z,int code){
    z=reduce(z,16);
    F a=z-theta(z);
    F b=reduce(a-expand(a,G[1]),16);
    F f=z*z;
    F t=gain::plus(f);
    t=t+expand(t,G[1]);
    if(!code)t=8*f-t;
    assert(gain::reduce(t,4)==F{});
    int c=reduce(t,32)[0];
    bool hi=(b==mon(1,8)+mon(3,8));
    assert(hi||b==mon(5,8));
    if(code==262||code==510)hi=!hi;
    assert(c==(hi?28:12));
}
void table(const Basis&A,const vector<F>&Q){
    Moments target=combine({},moment(Q.at(0),true),-1);
    for(F q:Q)residue_test(q,0);
    Basis B=gain::sum_order(A);
    vector<F>L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    map<int,set<F>> counts;
    auto gen=[&](auto&&self,int i,F z)->void{
        if(i<8){
            for(int l=0;l<16;l+=D[i][i],z=z+D[i])self(self,i+1,z);
            return;
        }
        z=reduce(z,16);
        if(residue(z)!=one||projective(z,16)!=z)return;
        auto it=possible.find(reduce(z,8));
        if(it==possible.end()||moment(z,false,true)!=target)return;
        for(auto s:it->second){
            assert(s.code==263||s.code==262||s.code==510);
            residue_test(z,s.code);
            counts[s.code].insert(z);
        }
    };
    gen(gen,0,F{});
    for(int c:{262,263,510})assert(counts[c].size()==1024);
}
void rowtest(Gs a){
    for(int h:Hgroup)assert(!(a[h].a%4)&&(a[h].b%2));
    assert(!((a[0].b-a[4].b)%8));
}
template<class Action> void run(Action action){
    int n=0,pruned=0,twenty=0,count=0;set<int> allOrders;
    set<int> orders;
    realpair1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if((signs&8)&&j==18){
            if(!n)table(H,v.q);
            ++n;
            Basic test(e.w,z);
            rowtest(test.c0);
            test.gen(p[0].rows,[&](const Pack&r){
                if(test.test(r))return;
                int m=modes(r);
                if(m==1||m==3)
                    for(auto a:r.cells)if(a[8])rowtest(rot(a));
            });
            signs|=5;
            if(!z[gg::R]){
                assert(!z[gg::R+3]&&abs(z[V+3])==P/2);
                ++pruned;return;
            }
        }
        if(signs&8){++twenty;orders.insert(j);assert(signs&4);}
        allOrders.insert(j);++count;
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(n==30&&pruned==12&&twenty==126&&orders.size()==10);
    assert(count==1094&&allOrders.size()==29);
    cout<<"Mixed square "<<n<<" "<<pruned<<" "<<twenty<<" "<<orders.size()<<" "<<count<<endl;
}
}
#ifndef OCT60_SQUAREMIX_EXTRA
int main(){
    wide::init();
    energy1791::read();
    squaremix1791::run([](auto&&...){});
}
#endif
