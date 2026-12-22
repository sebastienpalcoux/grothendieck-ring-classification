// Signed block obstruction at conductor 60. Uses the order list of oct60base.
#define OCT60_EXTRA
#include "oct60base.cc"

namespace gain {
const F Y = {0,-3,0,1};
F reduce(F a,int m) {
    for(int &t:a) t=rem(t,m);
    return a;
}
bool div(F a,int m) { return reduce(a,m)==F{}; }
F theta(F a) { return expand(a,G[4]); }
F rho(F a) { return expand(a,G[5]); }
F plus(F a) { return a+theta(a); }
F at_one(F a) {
    for(int i=0;i<15;i++,a=a*generator) if(residue(a)==one) return a;
    assert(false);
    return F{};
}
set<F> classes;
int targets() {
    int n=0;
    F q0=at_one(U.at(1791));
    for(F a:lifts[1]) for(F b:lifts[2]) {
        F q=q0*a*b;
        if(rem(dot(q,tr),16)) continue;
        F t=inverse(q);
        bool ok=true;
        for(auto &g:G) for(auto &h:G)
            if(rem(dot(expand(q,g)*expand(q,h)*t,tr),16)) ok=false;
        if(!ok) continue;
        assert(!div(plus(q-rho(q)),8));
        n++;
    }
    return n;
}

// Intersect a Z_2-lattice with trace congruences, one at a time.
// Each nontrivial intersection is a unimodular row change followed
// by a power of two on the pivot row.
void restrict_to(vector<F>& B,const Basis& H,int d){
    for(const F &h:H) {
        int k=-1,w=d;
        vector<int> a;
        for(int j=0;j<int(B.size());j++) {
            int z=rem(pairing(h,B[j]),d);
            a.push_back(z);
            if(z && (z&-z)<w) {w=z&-z; k=j;}
        }
        if(k<0) continue;
        F v=invodd(a[k]/w)*B[k];
        for(int j=0;j<int(B.size());j++) if(j!=k) B[j]=B[j]-(a[j]/w)*v;
        B[k]=(d/w)*v;
    }
}
Basis sum_order(const Basis& H) {
    vector<F> A;
    for(const F& b:H) for(auto &g:G) A.push_back(expand(b,g));
    return hnf(A);
}
vector<F> reltrace() {
    return {x,mon(3),mon(5),mon(7),F{7,0,-10,0,2},F{22,0,-23,0,0,0,1}};
}
bool low(const vector<F>& B){
    F z{};
    for(auto a:B) if(!div(a,2)) {
        a=reduce(a,2);
        if(residue(a)!=one || (z!=F{} && z!=a)) return false;
        z=a;
    }
    if(z==F{}) return true;
    // Search modulo eight for a global class with the required signs
    // and unit part at three. Membership is invariant by odd scaling.
    vector<F> A(B);
    for(int j=0;j<8;j++) A.push_back(mon(j,8));
    Basis H=hnf(A);
    for(const F &v:classes) if(contains(H,v)) return false;
    return true;
}
bool plus_test(vector<F> B) {
    // Intersect with 2O and test the image under 1+theta.
    for(int k=0;k<8;k++){
        int l=-1;
        for(int j=0;j<int(B.size());j++) if(B[j][k]&1){
            if(l<0) l=j;
            else B[j]=B[j]-B[l];
        }
        if(l>=0) B[l]=2*B[l];
    }
    for(auto a:B) if(!div(plus(a),4)) return false;
    return true;
}
bool norm_test(const Basis& H,int d){
    // a=2*s*z, z in Z_2[Y], rho(z)=z.
    vector<F> B;
    for(int k=0;k<4;k++) B.push_back(s*powr(Y,k));
    restrict_to(B,H,d/2);
    for(int mask=0;mask<4096;mask++){
        F b{};
        for(int k=0;k<4;k++) b=b+((mask>>(3*k))&7)*B[k];
        if(div(plus(b),4)) continue;
        F z=invodd(3)*(s*b);
        assert(rho(z)==z);
        int den=residue(z)==F{}?4:1;
        F n=z*theta(z);
        n=n*expand(n,G[2]);
        for(int i=1;i<8;i++) assert(n[i]==0);
        assert(n[0]%den==0 && (n[0]/den)%2==1);
        int a=rem(n[0]/den,8);
        if(a==5 || a==7) return false;
    }
    return true;
}
int test_order(const Basis& H){
    Basis A=sum_order(H);
    int d=2<<(index2(H)/4);
    auto B=reltrace();
    restrict_to(B,A,d);
    if(!low(B)) return 1;
    if(!plus_test(B)) return 2;
    if(!norm_test(A,d)) return 3;
    return 4;
}
void setup_classes(){
    int n;cin>>n;
    for(int j=0;j<n;j++) {
        F e;for(int &x:e) cin>>x;
        e=at_one(e);
        for(auto a:lifts[1]) for(auto b:lifts[2]) classes.insert(reduce(e*a*b,8));
    }
    assert(cin);
}
} // namespace gain

#ifndef OCT60_GAIN_EXTRA
int main() {
    for(int i=0;i<7;i++) for(int &t:fu[i]) cin>>t;
    for(int k=0;k<10;k++) {
        int i;cin>>i;
        for(int &t:U[i]) cin>>t;
    }
    assert(cin && U.size()==10);
    setup();
    gain::setup_classes();
    cout<<gain::targets()<<" "<<gain::classes.size()<<"\n";
    for(auto [i,u]:U) {
        solve(i,0,1);
        if(i<600) for(int r:{0,5,10}) solve(i,r,2);
    }
    for(int h:{16,20}) {
        Vec<5> counts{};
        for(auto &[H,T]:orders) if(index2(H)==h) {
            int j=!T.count(1791)?0:gain::test_order(H);
            counts[j]++;
        }
        for(int a:counts) cout<<a<<" ";
        cout<<"\n";
    }
}
#endif
