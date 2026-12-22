// Parity of signed pairs at denominator four.
// Assertions required. Arguments: projection list, frame records,
// masks of the preceding match, output masks.
#define OCTMULTIQUARTERMATCH_INCLUDE
#include "octmultiquartermatch.cc"
namespace quarterequal120{
using namespace quartermatch120;
using quartermatch120::Datum;
using quartermatch120::Traits;
using quartermatch120::Source;

struct Par{
    GR&G;
    explicit Par(GR&G):G(G){}
    using K3=array<PTag,3>;
    static int odd(int z,int n){
       int b=0;for(int j=0;j<4;j++)b|=((z>>(8*j+n/4))&3)<<(4*j);return b;
    }
    static int odd(const Mat&C,int n){
       int b=0;auto c=four120::Space::cv(C[0].divide(n/4));for(int j=0;j<4;j++)b=16*b+(c[2*j+1]&3);return b;
    }
    static int odd(const Datum&d){return odd(local_row(d.x),d.n);}
    map<PTag,map<K3,set<int>>>B;
    const set<int>&res(PTag I,K3 q){
       sort(q.begin(),q.end());auto[it,f]=B[I].try_emplace(q);auto&O=it->second;if(!f)return O;
       auto&V=G.get(I);auto&a=G.get(q[0]),&b=G.get(q[1]),&c=G.get(q[2]);
       if(V.empty()||a.empty()||b.empty()||c.empty())return O;
       for(auto&[u,x]:V)for(auto&[i,y]:a)for(auto&[j,z]:b){
           auto p=c.find(u-i-j);if(p==c.end())continue;
           int v=p->second,U=(y|z|v)&~1;
           if((U&2)||(__builtin_popcount(U)>1&&int(y>1)+int(z>1)+int(v>1)>=2)){
              O.insert((odd(u.z,0)+odd(i.z,q[0].n)+odd(j.z,q[1].n)+odd(p->first.z,q[2].n))&0x3333);
           }
       }
       return O;
    }
};

struct Record{
   PTag tag;int odd,parity,detect;
   explicit Record(const Datum&d):tag(PTag::make(d)),odd(Par::odd(d)){
       auto C=local_row(d.x);for(auto&v:C)v=v.divide(d.n/4);
       parity=coeff(C);detect=split(C);
   }
   // First and second power-basis coordinates of (lambda_h-chi4(h))/2.
   static int coeff(const Mat&C){
       int m=0;auto a=C[0].inv();
       for(int h=1;h<8;h++){
          auto y=C[h]*a-Z{U(sign(4,h))};
          assert(!(y.a&1)&&!(y.b&1));
          m=m*4+((y.a>>1)&1)+2*((y.b>>1)&1);
       }
       return m;
   }
   static int split(const Mat&C){return ((C[1]*C[0].inv()).b>>1)&1;}
};
struct Equal{
   Par& R;
   PTag I;
   int odd,m;
   map<Datum,Record>M;
   Equal(Par&R,const Traits&t):R(R),I(PTag::make(t.C,0,0)),
           odd(Par::odd(t.C,0)),m(Record::coeff(t.C)){
       assert(!Record::split(t.C));
   }
   const Record&get(const Datum&d){return M.try_emplace(d,d).first->second;}
   bool good(const Datum&a,const Datum&b,const Datum&c){
       const Record&x=get(a),&y=get(b),&z=get(c);
       if(m^x.parity^y.parity^z.parity)return false;
       auto&S=R.res(I,{x.tag,y.tag,z.tag});
       if(!S.count((odd+x.odd+y.odd+z.odd)&0x3333))return false;
       assert(a.s==8&&b.s==8&&c.s==8);
       assert(x.detect==(a.n==4));assert(y.detect==(b.n==4));
       assert(z.detect==(c.n==4));
       return true;
   }
};
struct Pools{
    GR G;
    Par P;
    explicit Pools(const Basis&E):G(E),P(G){}
};
void run(const char*prefix,const char*src,const char*input,const char*dest){
    Source D(prefix,src);
    ifstream in(input,ios::binary);assert(in);
    ofstream out(dest,ios::binary);assert(out);
    map<int,Pools>K;F cnt{};array<ll,2>N{};
    set<int> orders,projections;
    for(int j=0;j<int(D.A.size());j++){
       int v=in.get();assert(v>=0&&v<128);
       int bits=0;
       if(v){
           auto&a=D.A[j];auto&r=D.L.at(a.pos-1);
           assert(mass(r)[5]==8);int e=D.index(j,2);
           Pools&k=K.try_emplace(e,D.R.E[e]).first->second;
           Traits t(r,a,2);Grid G(t,D.system(e,j));
           W2 H(t,G);H.run();Fast z(H,k.G);Equal L(k.P,t);
           z.run([&](const Datum&a,const Datum&b,const Datum&c){return L.good(a,b,c);});
           for(auto&[q,n]:z.h){
               int b=(q==tags[1]?0:1);
               assert(q==tags[1+2*b]&&(v&(1<<(1+2*b))));
               bits|=1<<b;cnt[b]++;N[b]+=n;
           }
           if(bits){
               cnt[2]++;orders.insert(r.id);projections.insert(a.pos);
           }
       }
       out.put(char(bits));
    }
    assert(in.get()==EOF);
    out.close();assert(out);
    for(int b=0;b<2;b++)cout<<"Equal "<<4+4*b<<" "<<cnt[b]<<" "<<N[b]<<endl;
    cout<<"Retained "<<cnt[2]<<" "<<projections.size()<<" "<<orders.size()<<endl;
}
}
#ifndef OCTMULTIQUARTEREQUAL_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    quarterequal120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
