// Moment tests for q=32 at dyadic level 16.
// Run separately, or pass j and the input and output record paths.
// Input must be the corresponding record file of octmultilight.
#define OCTMULTILIGHT_INCLUDE
#include "octmultilight.cc"

namespace sparse120 {
using namespace uppermom;
using low120::LowRecord;

// Use T(beta) = 32 mod 64 also with the factor rho^2.
Slice first(const Basis&W,int j){
    if(!j)return induction(W);
    Slice S(strip(kernel(W,255),2),2);
    if(S.empty)return S;
    auto odd=[](const F&z){
        int a=tr(mul(residue(z,64),prod(rho,rho),64));
        assert(!(a%32));
        return rem2(a/32,2);
    };
    int i=0;while(i<int(S.R.size())&&!odd(S.R[i]))i++;
    if(i<int(S.R.size())){
        if(!odd(S.x))S.x=S.x+S.R[i];
        for(int k=0;k<int(S.R.size());k++)
            if(i!=k&&odd(S.R[k]))S.R[k]=S.R[k]+S.R[i];
        S.R[i]=2*S.R[i];S.v=adapt(S.R);
    }
    if(!odd(S.x))S.empty=true;
    return S;
}

// As uppermom::Positive, for each list of words and either j.
template<int K>
struct First:Solver<K>{
    using Solver<K>::B;using Solver<K>::ref;using Solver<K>::hits;
    using Solver<K>::exact;using Solver<K>::small;using Solver<K>::split;
    bool passes(const Basis&W,int j){
        for(int i=0;i<K;i++)B.B[i][i]=1<<14;
        exact(first(W,j),j,0,true);
        if(!hits)return false;
        for(auto s:supports()){
            auto R=kernel(W,s.mask);
            if(s.d==1){small(s,R[0]);continue;}
            for(int i=0;i<=j;i++)cut(R);
            for(int n=j+1;n<2*(12+s.g);n++){
                Slice T(R,n);
                if(!T.empty)
                    split(T.R,T.v,T.x,n,s.g,0,4*(12+s.g)-2*n);
                cut(R);
            }
        }
        return B.solve(ref,false);
    }
};

int status(const Basis&E,int j){
    Basis W=doubled(E);
    Slice S(strip(kernel(W,254),j),j);
    if(S.each([&](F z){return C.good(z,j,false);}))return 0;
    if(!First<109>().passes(W,j))return 1;
    if(!First<full_count>().passes(W,j))return 2;
    return 3;
}

vector<LowRecord> filter(int j,const vector<LowRecord>&rows){
    if(powers.pos.empty()){powers.init();cosets.init();}
    map<Basis,int> checked;
    ll sizes[4]{},lifts[4]{},count[4]{};
    vector<LowRecord> out;
    set<int> ids;
    ll total=0;
    for(auto&r:rows){
        auto[it,fresh]=checked.try_emplace(r.E);
        if(fresh){
            it->second=status(r.E,j);
            sizes[it->second]++;
        }
        int k=it->second;
        lifts[k]+=r.ny;
        count[k]++;
        if(k==0||k==3){
            out.push_back(r);
            ids.insert(r.id);
            total+=r.ny;
        }
    }
    for(int i=0;i<4;i++)cout<<"Lattices "<<j<<" "<<i<<" "<<sizes[i]<<" "
        <<count[i]<<" "<<lifts[i]<<endl;
    cout<<"After moments "<<j<<" "<<checked.size()<<" "<<ids.size()<<" "
        <<out.size()<<" "<<total<<endl;
    return out;
}
}
#ifndef OCTMULTISPARSE_INCLUDE
int main(int argc,char**argv){
    using low120::LowRecord;
    if(argc==1){
        low120::init();
        for(int j:{2,0}){
            auto rows=light120::filter(light120::make_rows(j));
            sparse120::filter(j,rows);
        }
        return 0;
    }
    assert(argc==4);
    int j=stoi(argv[1]);assert(j==0||j==2);
    prepare();six120::C.init();
    vector<LowRecord> rows;
    ifstream f(argv[2]);assert(f);LowRecord r;
    while(r.read(f))rows.push_back(r);
    assert(f.eof()&&rows.size()==(j?14670:81166));
    auto out=sparse120::filter(j,rows);
    ofstream g(argv[3]);assert(g);
    for(auto&r:out)r.write(g);
    assert(g);
}
#endif
