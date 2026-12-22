#define OCT60_GAIN_EXTRA
#include "oct60gain.cc"

namespace fixed60 {
using gain::Y;
using gain::div;
using gain::plus;
using gain::theta;
using gain::reduce;

map<F,int> allowed[2];
int residues=0;
void read(){
    int n;cin>>n;
    for(int i=0;i<n;i++){
        F z;
        int e,c;cin>>e>>c;
        assert(cin&&(e==0||e==1)&&c>=0&&c<512);
        for(int& x:z)cin>>x;
        bool special=!e&&(c==504||c==505);
        for(int j=0;j<15;j++,z=z*generator)
        for(F a:lifts[1])for(F b:lifts[2]){
            F y=reduce(z*a*b,8);
            int t=0;while(t<8&&!(y[t]&1))t++;
            assert(t<8);
            auto key=reduce(invodd(y[t])*y,8);
            allowed[e][key]|=special?1:2;
        }
    }
    assert(cin);
    cout<<n<<" "<<allowed[0].size()<<" "<<allowed[1].size()<<"\n";
}

// Intersect with a congruence in the coordinates of the order.
template<class Test>
void impose(Basis& B,int m,Test test){
    int i=-1,d=m;F t;
    for(int j=0;j<8;j++){
        int w=t[j]=rem(test(B[j]),m);
        if(w&&(w&-w)<d){i=j;d=w&-w;}
    }
    if(i<0)return;
    F u=invodd(t[i]/d)*B[i];
    for(int j=0;j<8;j++)if(i!=j)B[j]=B[j]-(t[j]/d)*u;
    B[i]=(m/d)*u;
}
int classes(const Basis& A,bool fixed){
    int result=0;
    for(int k=0;k<4;k++){
        F w=(1<<(k/2))*(k%2?pi:one);
        Basis B;
        for(int i=0;i<8;i++)B[i]=mon(i);
        for(F a:A)impose(B,32,[&](F y){return pairing(y,w*a);});
        for(int i=0;i<8;i++){
            impose(B,1024,[&](F y){
                F a=plus(w*y);
                return (a+expand(a,G[1]))[i];
            });
            if(fixed)impose(B,32,[&](F y){
                F a=w*y;a=a+expand(a,G[1]);
                return (a+expand(a,G[2]))[i];
            });
        }
        bool possible=false;
        for(auto b:B)if(!div(plus(w*b),4))possible=true;
        if(!possible)continue;
        auto visit=[&](auto&self,int i,F y)->void{
            if(i<8){
                F a=reduce(B[i],8);
                int d=8;for(int t:a)if(t)d=min(d,t&-t);
                for(int j=0;j<8/d;j++,y=y+a)self(self,i+1,y);
                return;
            }
            if(div(plus(w*y),4)||residue(y)==F{})return;
            int t=0;while(!(y[t]&1))t++;
            auto it=allowed[k%2].find(reduce(invodd(y[t])*y,8));
            if(it==allowed[k%2].end())return;
            residues++;
            if(k==2&&it->second==1)result|=1;
            else result|=2;
        };
        visit(visit,0,F{});
    }
    return result;
}

// If rho(a)=-a and (1+theta)a does not vanish mod 8,
// v_2(a)<2. Test the odd part of N_{Q(Y)/Q}(a/s) mod 8.
bool norm_test(const Basis& A){
    vector<F> B;
    for(int j=0;j<4;j++)B.push_back(s*powr(Y,j));
    gain::restrict_to(B,A,32);
    F t=invodd(3)*s;
    for(int h=0;h<65536;h++){
       F a{};
       for(int j=0;j<4;j++)a=a+((h>>(4*j))&15)*B[j];
       if(div(plus(a),8))continue;
       F z=a*t;
       if(div(z,2))for(int&v:z)v/=2;
       F n=z*theta(z);
       n=n*expand(n,G[2]);
       int b=residue(z)==F{}?4:1;
       assert(n[0]%b==0&&(n[0]/b)%2==1);
       int r=rem(n[0]/b,8);
       if(r==5||r==7)return false;
    }
    return true;
}
}
#ifndef OCT60_FIXED_EXTRA
int main(){
    for(int i=0;i<7;i++)for(int &t:fu[i])cin>>t;
    for(int k=0;k<10;k++){
        int i;cin>>i;
        for(int &t:U[i])cin>>t;
    }
    assert(cin&&U.size()==10);
    setup();gain::setup_classes();fixed60::read();
    solve(1791,0,1);
    int all=0,n=0;
    Vec<4> rest{},additional{};
    for(const auto& [H,t]:orders)if(index2(H)==16){
        all++;
        if(gain::test_order(H)==4)continue;
        int j=n++;
        Basis A=gain::sum_order(H);
        int h=fixed60::classes(A,false);
        bool norm=fixed60::norm_test(A);
        if(norm&&h<2){cout<<j<<" ";additional[h]++;}
        h=fixed60::classes(A,true);
        rest[h]++;
    }
    cout<<"\n"<<all<<" "<<n<<" "<<fixed60::residues<<"\n";
    for(int t:rest)cout<<t<<" ";
    cout<<"\n";
    for(int t:additional)cout<<t<<" ";
    cout<<"\n";
}
#endif
