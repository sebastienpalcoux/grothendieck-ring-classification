// Inactive columns on signed pairs at denominator four.
// C++17 with assertions. Inputs as in quarterfull, using its output mask.
#define OCTMULTIQUARTERFULL_INCLUDE
#include "octmultiquarterfull.cc"

namespace quarterdouble120 {
using namespace quarterfull120;
using quarterfull120::Datum;
using quarterfull120::Traits;
using quarterfull120::Source;

bool double_mass(const Traits&t,const Datum&a,const Datum&b,const Datum&c){
    for(int i:{0,1,6}){
        int total=0;
        for(auto p:{&a,&b,&c})total+=8*(p->n?2:1)*p->x[i]*p->x[i];
        if(total>t.xn[i])return false;
    }
    return true;
}
void run(const char*prefix,const char*src,const char*input){
    Source D(prefix,src);
    ifstream in(input,ios::binary);assert(in);
    map<int,Odd7>O;map<int,Pools>K;Mix19 J;
    ll lifts=0,matches=0,passed=0,nonzero=0;
    for(int j=0;j<int(D.A.size());j++){
        int v=in.get();assert(v==0||v==15);
        if(!v)continue;
        lifts++;
        auto&a=D.A[j];auto&r=D.L.at(a.pos-1);
        int e=D.index(j,2);
        Pools&k=K.try_emplace(e,D.R.E[e]).first->second;
        Traits t(r,a,2);Grid G(t,D.system(e,j));
        W2 H(t,G);H.run();Fast z(H,k.G);
        Filter L(k.P,t,J,O.try_emplace(e,k.G).first->second);
        z.run([&](const Datum&a,const Datum&b,const Datum&c){
            if(!L.accept(a,b,c))return false;
            matches++;
            if(!double_mass(t,a,b,c))return false;
            passed++;
            const Datum*p=&a,*q=&b,*w=&c;
            if(p->n){if(q->n)swap(p,w);else swap(p,q);}
            assert(!p->n&&q->n==4&&w->n==4);
            // Four times the even part of 128c, in the basis 1,i.
            int a0=2*q->x[6],a1=q->x[0]+q->x[1];
            int b0=2*w->x[6],b1=w->x[0]+w->x[1];
            if((a0+b0||a1+b1)&&(a0-b0||a1-b1)){
                ++nonzero;
                assert((a0+b0)*(a0-b0)==0);
                assert((a1+b1)*(a1-b1)==0);
            }
            return true;
        });
        assert(L.bits==v);
    }
    assert(in.get()==EOF&&lifts==704&&matches==247296);
    cout<<"Doubling "<<lifts<<" "<<matches<<" "<<passed<<" "<<nonzero<<endl;
}
}
#ifndef OCTMULTIQUARTERDOUBLE_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);
    quarterdouble120::run(argv[1],argv[2],argv[3]);
}
#endif
