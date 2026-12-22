// q=64, j=2 in the elementary field at conductor 120.
// c++ -std=c++17 -O3 octmultisecond.cc -o octmultisecond
#define OCTMULTISIX_INCLUDE
#include "octmultisix.cc"
namespace second120 {
using namespace six120;
using Profile = pair<int,F>; // binary factor mask, projective cube at 3
constexpr int j=2;
F normalizer;
optional<Profile> profile(F z,int n,bool induction){
    z=residue(z,16);
    assert(res(z));
    int k=0;
    while(res(z)!=1){
        z=mul(z,normalizer,16);
        ++k; assert(k<3);
    }
    optional<Profile> out;
    for(int m:C.coarse[pack3(z)]){
        auto& t=C.masks[m];
        auto w=normal(mul(z,t.inv,16),16);
        auto it=C.H.find(pack4(w));
        if(it==C.H.end())continue;
        assert(it->second.size()==1);
        auto [a,b]=it->second.front();
        int s=t.sig^((n&1)?C.sigpi:0);
        if((s==0||s==255)!=induction)continue;
        F u=mododd(prod(a,t.a),3);
        if(induction){
            assert(!k);
            F v=mododd(prod(b,t.b),5);
            if(!C.negative(u,3,m,n)||!C.negative(v,5,m,n))continue;
        }
        // The correction removes the normalizer in the cube.
        F f=mododd(prod(powodd(rho,3*n,3),powodd(normalizer,24-3*k,3)),3);
        F r=normalodd(prod(f,u),3);
        assert(!out);
        out=make_pair(m,r);
    }
    return out;
}
int subgroup(F r){
    int H=0;
    for(int g=0;g<8;g++)
        if(mododd(act(g,r)-r,3)==F{}||mododd(act(g,r)+r,3)==F{})H|=1<<g;
    return H;
}
// Mask of the characters with nontrivial restriction to H.
int modes(int H){
    int m=0;
    for(int i=1;i<8;i++)for(int h=1;h<8;h++)
        if((H>>h&1)&&sign(h,i)<0)m|=1<<i;
    return m;
}
void add_differences(Lattice& J,F x,int H){
    for(int h=1;h<8;h++)if(H>>h&1)J.add(act(h,x)-x);
}
struct Rows{
    int H;
    F target;
    Lattice& J;
    vector<F> R;
    vector<int> v;
    F f;
    int n;
    bool negative;
    void visit(int i,F z){
        if(i==int(R.size())){
            if(!res(z))return;
            auto p=profile(z,n,false);
            if(!p||(p->first&1)||p->second!=target)return;
            F x=mul(f,residue(z,J.q),J.q);
            if(negative)J.add(x);else add_differences(J,x,H);
            return;
        }
        int m=max(0,(19-v[i])/4);

        for(int a=0;a<(1<<m);a++){
            visit(i+1,z);
            z=residue(z+R[i],P);
        }
    }
    void run(const Basis& W,int mask,int cutoff,bool neg=false){
        negative=neg;
        R=kernel(W,mask);
        f=one;
        for(n=0;n<cutoff;n++){
            if(n>=j){
                v=adapt(R);
                if(v.front()==0)visit(0,{});
            }
            cut(R);
            f=mul(f,rho,J.q);
        }
        for(F z:R){
            auto x=mul(f,residue(z,J.q),J.q);
            if(negative)J.add(x);else add_differences(J,x,H);
        }
    }
};
int check_order(const Basis& W,bool& forced){
    map<F,set<F>> T;
    map<F,set<F>> D;
    int cls=0;
    Slice S(strip(kernel(W,255),j),j,true);
    S.each([&](F z){
        auto p=profile(z,j,true);
        if(p){
            assert(!cls||cls==p->first);
            int signs=0;
            for(int i=1;i<8;i++)if(mododd(act(i,p->second)+p->second,3)==F{})signs|=1<<i;
            if(p->first==280)assert(signs==48);
            else assert(signs==60||signs==204||signs==240);
            cls=p->first;
            F x=mul(power(rho,j,16),residue(z,16),16);
            T[p->second].insert(residue(act(1,x)-x,4));
            x=mul(power(rho,j,64),residue(z,64),64);
            D[p->second].insert(residue(act(1,x)-x,64));
        }
        return false;
    });
    assert(cls==280||cls==286);
    S.shrink();forced=true;
    for(auto& [r,V]:D){
        int H=subgroup(r);
        assert(H==(cls==280?51:255));
        Lattice J(64);
        Rows A{H,r,J};
        A.run(W,modes(H),H==255?4:0);
        for(auto& z:S.R){
           F x=mul(power(rho,j,64),residue(z,64),64);
           J.add(act(1,x)-x);
        }
        for(F v:V)if(J.contains(v))forced=false;
    }
    for(auto& [r,V]:T){
        int H=subgroup(r);
        assert(H==(cls==280?51:255));
        if(H!=51)return cls;
        Lattice J(4);
        for(F x:kernel(W,modes(H)))add_differences(J,x,H);
        Rows A{H,r,J};
        for(int h:{4,5})A.run(W,modes(1|(1<<h)),8,true);
        for(F v:V)if(J.contains(v))return cls;
    }
    return 0;
}
void roots(){
    F a={0,2,5,2},b={-3,-5,4,3};
    for(int m:{280,286}){
        F v=prod(rho,rho);
        for(int i=2;i<11;i++)if(m>>(i-2)&1)v=prod(v,generators[i]);
        assert(signature(v)==0);
        assert(prod(prod(a,a),v)==act(1,v));
        assert(prod(prod(b,b),v)==act(2,v));
        F c=m==280?one:phi;
        assert(prod(prod(c,c),v)==act(4,v));
    }
}
void check(){
    prepare();C.init();powers.init();cosets.init();
    normalizer=prod(generators[4],generators[4]);
    roots();
    auto V=supports();
    auto all=orders(j);
    map<Basis,int> W;
    for(auto& A:all)W[orbit_order(A)]++;
    assert(all.size()==1781&&W.size()==1433);
    map<int,int> counts,required;
    int k=0;
    for(auto& [w,n]:W){
        ++k;
        if(!odd_possible(kernel(w,254),j)&&!parity_possible(kernel(w,255),j)){
            counts[1]++;continue;
        }
        if(!Solver<192>().passes(w,j,V)){counts[2]++;continue;}
        if(!Solver<full_count>().passes(w,j,V)){counts[3]++;continue;}
        assert(n==1);
        bool forced=false;
        int m=check_order(w,forced);
        if(forced)required[m]++;
        ++counts[m];
        cout<<"Order "<<k<<" class "<<m<<" signed "<<forced<<endl;
    }
    for(auto [a,b]:counts)cout<<"Status "<<a<<" count "<<b<<endl;
    assert(counts[1]==601&&counts[2]==721&&counts[3]==67);
    assert(counts[0]==4&&counts[280]==18&&counts[286]==22);
    assert(required[280]==15&&required[286]==18);
}
}
#ifndef OCTMULTISECOND_INCLUDE
int main(){second120::check();}
#endif
