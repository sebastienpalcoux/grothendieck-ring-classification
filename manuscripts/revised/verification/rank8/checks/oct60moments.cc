#define OCT60_GAIN_EXTRA
#include "oct60gain.cc"

namespace moments {
using gain::at_one;
using gain::reduce;
using gain::sum_order;
using gain::Y;

// The local class of q, modulo 32, up to odd scaling and the
// square multipliers of the order calculation.
F base;
map<F,F> digit[5];
bool positive_class(F a){
    a=a*base;
    if(!gain::div(a-one,2))return false;
    for(int i=1;i<=4;i++){
        int m=2<<i;
        a=normed(a);
        auto it=digit[i].find(reduce(a,m));
        if(it==digit[i].end())return false;
        a=a*it->second;
    }
    assert(gain::div(normed(a)-one,32));
    return true;
}
void classes(const Basis& units){
    base=inverse(at_one(U.at(1791)));
    for(int i=1;i<=4;i++)for(auto a:lifts[i]){
        auto k=reduce(normed(a),2<<i);
        assert(!digit[i].count(k));
        digit[i][k]=inverse(a);
    }
    for(int k=0;k<512;k++){
        F a=one;
        for(int j=0;j<7;j++)if((k>>j)&1)a=a*units[j];
        if(k&128)a=a*s;
        if(k&256)a=a*Y;
        assert(positive_class(at_one(a))==(k==511));
    }
}

int product(int a,int b){return ((a+b-(a&b&1)*2)&7);}
int val(F a){
    int w=0;for(int t:a)w|=t;
    if(!w)return 32;
    int v=__builtin_ctz(w);
    for(int &t:a)t>>=v;
    return 2*v+(residue(a)==F{});
}

// Intersection with one linear congruence.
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

// A projective chart of the elements of residue one.
// The coefficient of the pivot with residue 1 is made equal to 1.
bool chart(Basis& B){
    int k=0;
    for(int l=0;l<8;l++){
       int i=k;
       while(i<8&&!residue(B[i])[l])i++;
       if(i==8)continue;
       swap(B[i],B[k]);
       for(int j=0;j<8;j++)if(k!=j&&residue(B[j])[l])B[j]=B[j]-B[k];
       k++;
    }
    if(residue(B[0])!=one)return false;
    for(int j=1;j<k;j++)B[j]=2*B[j];
    for(int j=1;j<8;j++)assert(residue(B[j])==F{});
    return true;
}

// A term is either c U_j, with U_0=1, or c times a product of
// U_j-1 for a string of two to four nonzero digits.
struct Term{int c,word;};
struct Witness{
    int m;
    vector<Term> terms;
    ll checked=0;
    int eval(F a,int k)const{
        F u[8],w=inverse(a),t{};
        for(int i=0;i<8;i++){
            u[i]=expand(a,G[i])*w;
            if((i&k&1))u[i]=u[i]*(s-2*one);
        }
        for(auto [c,p]:terms){
            if(p<8)t=t+c*u[p];
            else{
                F z=c*one;
                for(int j=p;j;j/=10)z=z*(u[j%10]-one);
                t=t+z;
            }
        }
        if(k&1)a=a*pi;
        return rem(ll(dot(a*a*t,tr))<<(k&~1));
    }
    // Interpolation with factorial weights, k = 2v_2(alpha).
    void check(const Basis& B,int k,int h,int target=0,bool weighted=false){
        int modulus=m*h*(weighted?4:1);
        int limit=2*(__builtin_ctz(modulus)-k-1);
        if(limit<=0)return;
        auto rec=[&](auto&self,int j,F a,int n)->void{
            if(j==8){
                checked++;
                int value=eval(a,k);
                if(weighted){
                    F r=one;
                    for(auto& g:G)r=r*expand(a,g);
                    value=rem(ll(value)*(5-r[0]));
                }
                assert(rem(value-target,modulus)==0);
                return;
            }
            int cost=val(B[j]);assert(cost);
            for(int z=1;n>0;z++,a=a+B[j]){
                self(self,j+1,a,n);
                n-=cost+2*__builtin_ctz(z);
            }
        };
        rec(rec,1,B[0],limit);
    }
    void units(Basis B){
        assert(chart(B));
        ll count=0,positive=0;
        for(int z=0;z<128;z++){
            Basis T=B;
            for(int j=1;j<8;j++){
                if((z>>(j-1))&1)T[0]=T[0]+B[j];
                T[j]=2*B[j];
            }
            bool pos=positive_class(T[0]);
            auto residues=[&](auto&self,int j,F a)->void{
                if(j==8){
                    assert(positive_class(a)==pos);
                    count++;positive+=pos;
                    return;
                }
                int w=max(0,5-val(T[j])/2);
                for(int i=0;i<(1<<w);i++,a=a+T[j])self(self,j+1,a);
            };
            residues(residues,1,T[0]);
            check(T,0,1,pos?m/2:0);
        }
        cout<<" "<<count<<" "<<positive;
    }
    void verify(const Basis& H){
        Basis A=sum_order(H);assert(A==H);
        int n=0;
        for(int mask=0;mask<2187;mask++){
            F v=one;
            int h=1;
            for(int t=mask,j=1;j<8;j++,t/=3)
                if(t%3){v[j]=(t%3==1?1:-1);h++;}
            bool ok=true;
            for(int i=1;i<8;i++)if(v[i])for(int j=0;j<8;j++)
                if(v[product(i,j)]!=v[i]*v[j])ok=false;
            if(!ok)continue;
            n++;
            for(int k=0;k<12;k++){
                Basis B;
                for(int j=0;j<8;j++)B[j]=mon(j);
                F w=(k&1?pi:one);
                for(auto a:A)impose(B,64>>(k/2),[&](F x){return pairing(x,w*a);});
                if(h==1&&k==0){
                    units(hnf(vector<F>(B.begin(),B.end())));
                    continue;
                }
                impose(B,32768,[&](F x){return dot(w*x,tr);});
                for(int i=1;i<8;i++)if(v[i])
                for(int j=0;j<8;j++)impose(B,32768,[&](F x){
                    return (expand(w*x,G[i])-v[i]*(w*x))[j];
                });
                if(chart(B))check(B,k,h);
            }
        }
        cout<<" "<<n<<" "<<checked<<"\n";
    }
};
}
#ifndef OCT60_MOMENTS_EXTRA
int main(){
    Basis units{};
    for(int i=0;i<7;i++) for(int& t:units[i])cin>>t;
    for(int k=0;k<10;k++){
       int j;cin>>j;for(int& t:U[j])cin>>t;
    }
    fu=units;
    assert(cin&&U.size()==10);
    setup();gain::setup_classes();moments::classes(units);
    solve(1791,0,1);
    int j=0,n=0;
    for(auto& [H,t]:orders)if(index2(H)==20){
        if(gain::test_order(H)!=4){
            Basis L=H;
            for(int i:{2,4})if(L[i][5]==8)L[i][5]=0;
            const Basis H00={one,F{0,4,0,12,0,4,0,8},F{0,0,2,0,0,0,6},F{0,0,0,16,0,8},
                           F{0,0,0,0,4,0,4},mon(5,16),mon(6,8),mon(7,16)};
            if(L!=H00){
               cout<<j;
               int id,count;moments::Witness w{};
               cin>>id>>w.m>>count;
               assert(cin&&id==j&&count>0&&count<=64);
               assert(w.m>=2&&w.m<=4096&&(w.m&(w.m-1))==0);
               for(int i=0;i<count;i++){
                   moments::Term r{};cin>>r.c>>r.word;
                   assert(cin&&0<r.c&&r.c<w.m&&0<=r.word);
                   if(r.word>4){
                       assert(100<=r.word&&r.word<=7777);
                       for(int t=r.word;t;t/=10)assert(t%10>=1&&t%10<=7);
                   }
                   w.terms.push_back(r);
               }
               w.verify(H);n++;
            }
        }
        j++;
    }
    assert((cin>>ws).eof());
    cout<<j<<" "<<n<<endl;
}
#endif
