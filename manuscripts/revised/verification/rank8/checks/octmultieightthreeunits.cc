// Three projective coefficient equations, at the pair (8,120).
// C++17, assertions enabled. Read the output of octmultieightthree.cc.
#define OCTMULTIUNITTRACE_INCLUDE
#include "octmultiunittrace.cc"
#include <fstream>
namespace joint120 {
using namespace unittrace120;
using Ex=pair<E7,int>;
using Key=pair<uint32_t,uint32_t>;
constexpr int maskB=286,stages=10;
F R[8],delta;
map<uint32_t,vector<Ex>> alpha;
set<Key> keys;

// z=alpha/rho^2 has the indicated square-root factor times
// E_3^a E_6^b E_5^c delta^t, b+t odd. Scalars are ignored.
void setup(){
    prepare();C.init();start();identities();
    for(int i=0;i<8;i++)for(int j=0;j<8;j++)gcd_sf[i][j]=gcd(sf[i],sf[j]);
    R[0]=one;R[1]=generators[2];R[2]=basis[3]-3*x;R[4]=-1*generators[3];
    for(int i:{3,5,6,7})R[i]=prod(R[lowbit(i)],R[i^lowbit(i)]);
    delta=half(R[6]+R[3]);
    F unit=half(half(prod(R[7],prod(invrho,invrho))));
    assert(prod(unit,prod(rho,rho))==R[7]&&prod(delta,delta)==E[4]);
    for(int a=0;a<8;a++)for(int b=0;b<16;b++)for(int c=0;c<4;c++){
       int t=(b+1)%2;
       auto z=mul(unit,t?delta:one,16);
       z=mul(z,power(E[2],a,16),16);
       z=mul(z,power(E[5],b,16),16);
       z=mul(z,power(E[4],c,16),16);
       E7 u{};u[2]=a;u[5]=b;u[4]=c;
       alpha[pack4(normal(z,16))].push_back({u,t});
    }
}
int mask_of(F z){
    z=normal(z,16);int result=-1;
    for(int t:C.coarse[pack3(z)]){
       auto w=normal(mul(z,C.masks[t].inv,16),16);
       if(C.H.count(pack4(w))){assert(result==-1);result=t;}
    }
    assert(result>=0);return result;
}
F translate(F z,int g){
    auto r=half(prod(act(g,rho),invrho));
    return mul(act(g,z),prod(r,r),16);
}
void seed(istream&in){
    int eps,count=0;
    F inv=power(base_m(maskB,16),95,16);
    while(in>>eps){
       F a,b;
       for(int&x:a)in>>x;
       for(int&x:b)in>>x;
       assert(in&&(eps==1||eps==-1));
       ++count;
       if(eps==-1)a=translate(a,5);
       assert(mask_of(a)==287&&mask_of(b)==maskB);
       Key key{~0u,~0u};
       for(int g=0;g<8;g++){
          auto q=pack4(normal(translate(a,g),16));
          F z=translate(b,g);
          assert(mask_of(z)==maskB);
          auto t=pack4(normal(mul(z,inv,16),16));
          key=min(key,{q,t});
       }
       assert(alpha.count(key.first));
       keys.insert(key);
       tor.targets.insert(key.second);
    }
    assert(in.eof()&&count==65536);
    tor.run();
    ll n=0;
    for(auto [a,b]:keys)n+=alpha.at(a).size()*tor.by.at(b).size();
    cout<<"Seeds "<<count<<" "<<keys.size()<<" "<<n<<endl;
}
// Radical coordinates multiplied by four, indexed by binary character.
F convert(F v,int p){
    F y=mododd(radical(v),p);F w{};
    for(int i=0;i<8;i++)w[eta[i]]=y[i];
    return w;
}
using J=array<int,3>;
struct Form{
    array<F,3> form;
    // Multiplication by y followed by the three coordinate extractions.
    // Remove sqrt(5) on both sides at 5 and sqrt(3) on A at 3.
    void set(F y,int p,bool A){
       int d=p==3&&A?1:p==5?4:0;
       int l[3]={1,2,7};
       for(int g=0;g<8;g++)for(int t=0;t<3;t++){
          int r=l[t]^d^g;
          form[t][g]=(p==3&&A&&t==1)?0:gcd_sf[r][g]*y[r]%p;
       }
    }
};
ll dot(const F&x,const F&y){
    ll v=0;
    for(int j=0;j<8;j++)v+=ll(x[j])*y[j];
    return v;
}
J value(const F&u,const Form&f,int p){
    J a;
    for(int k=0;k<3;k++)a[k]=int(dot(u,f.form[k])%p);
    return a;
}
bool match(J a,J b,int p){
    for(int k=0;k<3;k++)if(a[k]){
       for(int j=0;j<3;j++)if(j!=k&&(a[k]*b[j]-a[j]*b[k])%p)return false;
       return true;
    }
    return b==J{};
}
struct Layer{
   F base[2];
   vector<Form> A,B;
   vector<E7> shifts;
   ll count=0;
   void init(int l){
       auto&t=step[l];
       t.init(primes[l],l?step[l-1].q:period0);
       // Add a factor three to both periods of E_6 after computing
       // the usual lifts. Its three extra shifts are used in visit.
       if(t.p==3){assert(t.q[5]==16);t.q[5]*=3;}
       t.setup(maskB);int p=t.p;
       F f=p==3?R[6]:p==5?R[3]:R[7];
       base[0]=convert(f,p);base[1]=convert(prod(f,delta),p);
       for(auto&x:t.shifts){
           F v=t.eval(one,x);
           Form k{};k.set(v,p,false);B.push_back(k);
           if(!x[0]&&!x[1]&&!x[3]&&!x[6]){
              k.set(v,p,true);A.push_back(k);shifts.push_back(x);
           }
       }
   }
} layers[stages];
E7 add(E7 a,E7 b){for(int k=0;k<7;k++)a[k]+=b[k];return a;}

// Additional conditions at three. At the displayed periods,
// E_i^period is a scalar modulo 9 up to three times a combination
// of sqrt(2), sqrt(3), sqrt(30). Only B_0,B_2 need precision 9.
struct Three {
 F nine[2];
 F pp[7][12];
 int ss[7]={3,4,3,12,3,6,3};
 void init(){
   F beta=prod(rho,rho);
   for(int i=2;i<11;i++)if(maskB>>(i-2)&1)beta=mododd(prod(beta,generators[i]),9);
   nine[0]=beta;
   nine[1]=mododd(prod(beta,prod(generators[7],generators[7])),9);
   for(int l=0;l<7;l++){
      assert(step[1].q[l]%ss[l]==0);
      F v=convert(powodd(E[l],ss[l],9),9);
      assert(v[0]%3);
      for(int j=1;j<8;j++)assert(v[j]%((j==1||j==2||j==7)?3:9)==0);
      for(int n=0;n<ss[l];n++)pp[l][n]=powodd(E[l],n,9);
   }
 }
 bool ok(Ex b,int need){
   F v=nine[b.second];
   for(int l=0;l<7;l++)v=mododd(prod(v,pp[l][b.first[l]%ss[l]]),9);
   auto r=convert(v,9);
   assert(!(r[0]%3||r[2]%3||r[6]%3)&&r[4]%3);
   return !r[0]&&!(r[7]%3)&&!((r[2]/3-need*r[1])%3);
 }
} test3;

// Projective lookup at 241. Store all shifts of A in each fiber.
struct Moving{
 int inv[242]={};
 vector<int> next,pos,tags;
 Moving(){
    inv[1]=1;int p=241;
    for(int j=2;j<p;j++){
        inv[j]=p-(p/j)*inv[p%j]%p;
        assert(inv[j]*j%p==1);
    }
    pos.assign(241*241+242,-1);
 }
 int code(J u){
    if(u[0]){int t=inv[u[0]];return (t*u[1]%241)*241+(t*u[2]%241);}
    if(u[1])return 241*241+inv[u[1]]*u[2]%241;
    return u[2]?241*241+241:-1;
 }
 void store(const vector<J>& A){
    for(int k:tags)pos[k]=-1;
    tags.clear();next.resize(A.size());
    for(int j=0;j<int(A.size());j++){
       int k=code(A[j]);if(k<0)continue;
       if(pos[k]==-1)tags.push_back(k);
       next[j]=pos[k];pos[k]=j;
    }
 }
} map241;
void visit(int j,Ex a,Ex b){
 assert(0<=j&&j<stages);
 auto&T=layers[j];auto&S=step[j];int p=S.p;
 auto u=S.eval(T.base[a.second],a.first),v=S.eval(S.base[b.second],b.first);
 vector<J> A;
 A.reserve(T.A.size());for(auto&f:T.A)A.push_back(value(u,f,p));
 if(p==241)map241.store(A);
 for(int k=0;k<int(T.B.size());k++){
   J B=value(v,T.B[k],p);
   // Away from ramification the proportionality factor is a unit
   // if the rational coordinate of B is nonzero modulo p.
   bool unit=B==J{}&&p!=3&&p!=5&&dot(v,S.tests[0][k])%p;
   bool lookup=p==241&&B!=J{};
   int h=lookup?map241.pos[map241.code(B)]:0;
   for(;0<=h&&h<int(A.size());h=lookup?map241.next[h]:h+1){
      if((unit&&A[h]!=J{})||!match(A[h],B,p))continue;
      Ex c{add(a.first,T.shifts[h]),a.second},d{add(b.first,S.shifts[k]),b.second};
      if(p==3){
          auto s=S.eval(T.base[a.second],c.first);
          assert(s[0]&&!s[2]&&!s[4]&&!s[6]);
          int need=s[0]*s[3]%3;
          for(int l=0;l<3;l++){
             Ex q=d;q.first[5]+=16*l;
             if(!test3.ok(q,need))continue;
             for(int t=0;t<3;t++){
                 Ex r=c;r.first[5]+=16*t;
                 T.count++;visit(j+1,r,q);
             }
          }
      }else{
          T.count++;visit(j+1,c,d);
      }
   }
 }
}
void run(istream&in){
    setup();seed(in);
    for(int j=0;j<stages;j++)layers[j].init(j);
    test3.init();
    for(auto[a,b]:keys)for(auto x:alpha.at(a))for(auto y:tor.by.at(b))
        visit(0,x,y);
    for(int j=0;j<stages;j++)cout<<step[j].p<<" "<<layers[j].count<<endl;
    assert(!layers[stages-1].count);
}
}
int main(int n,char**c){
    assert(n==2);
    ifstream in(c[1]);assert(in);
    joint120::run(in);
}
