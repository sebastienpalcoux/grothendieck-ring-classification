// Equal quarter masses. C++17 with assertions. Input from octmultiquarter.
#define OCTMULTIQUARTER_INCLUDE
#include "octmultiquarter.cc"
namespace quarters120 {
using namespace quarter120;

// Record the two support patterns in the proof. An unsuccessful search
// stops at the first pattern that is not covered by the argument.
struct Equal : Fit {
    bool other=false, heavy=false;
    explicit Equal(const quarter120::Rows&t):Fit(t){lim=20000000;}
    void save(const quarter120::Node&a)override{
        int whole=0,small=0,large=0;
        for(int i:a.ix){
            const auto&y=t.rows[i];
            if(y.a==y.b){
               if(y.a==64)whole+=y.size;
               if(y.a==32&&y.n==6)small+=y.size;
               if(y.a==96&&y.n==6)large+=y.size;
            }
        }
        if(whole==6)return;
        if(small==6&&large==2){heavy=true;return;}
        other=true;
        work=lim+1;
    }
};
void projective(const Basis&E){
    for(int k:{255,36,60,102,164}){
        int n=k==255?2:6;
        for(const auto&[z,s]:glob::op(E,k,n).zs){
            int c=glob::colour(z,n).code;
            if(k==255)assert(c==163||c==165);
            else if(c==163||c==165)assert(k==164&&s==7);
        }
    }
}
struct Search{
    map<int,G23> C;
    set<Basis> seen;
    int all=0,first=0,second=0,other=0,kept=0;
    set<int> positions,orders,special;
    set<Basis> lat;
    bool check(const Entry&r,const Basis&o,Vac&v){
        if(r.u[46]!=16384||r.u[26]||r.u[48]||r.u[50]||r.u[52])return true;
        ++all;
        assert(r.u[25]==0&&r.u[27]==16384);
        assert((extra120::profile(r.u)==extra120::Profile{32,16,16,12,12,24,8,32,0,32,0,32,0,-8,32,8,-16}));
        auto i=C.find(r.id);
        if(i==C.end())i=C.emplace(r.id,common(o)).first;
        Stable S(r.u,2,v);
        FSpace H(5,S);assert(H.lambda()&&H.gamma());
        quarter120::Rows t(r.u,S,H,i->second,r.E);
        assert(t.div==14&&t.calls<=t.L&&t.B.b2==8&&t.B.b5==8);
        Equal x(t);x.run();
        if(x.other){++other;special.insert(r.position);return true;}
        assert(x.work<=x.lim);
        if(!x.heavy){++first;return false;}
        ++second;
        if(seen.insert(r.E).second)projective(r.E);
        return false;
    }
    void replay(istream&input,ostream&out){
        prepare();six120::C.init();
        auto O=basefour::orders(5,2);
        Vac v(32,Basis{},Gram(32,Basis{},{}),3);
        Entry r;
        while(r.read(input))if(check(r,O.at(r.id),v)){
           r.write(out);++kept;orders.insert(r.id);
           positions.insert(r.position);lat.insert(r.E);
        }
        assert(input.eof()&&out);
        cout<<"Equal "<<all<<" "<<first<<" "<<second<<" "<<seen.size()<<endl;
        cout<<"Special "<<other<<" "<<special.size()<<endl;
        cout<<"Left "<<kept<<" "<<positions.size()<<" "<<orders.size()<<" "<<lat.size()<<endl;
    }
};
}
#ifndef OCTMULTIQUARTERS_INCLUDE
int main(int argc,char**argv){
   assert(argc==3);
   ifstream f(argv[1]);assert(f);
   ofstream g(argv[2]);assert(g);
   quarters120::Search s;
   s.replay(f,g);
}
#endif
