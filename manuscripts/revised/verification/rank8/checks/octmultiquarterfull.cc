// Saturation of the signed coset sums.
// C++17 with assertions. Arguments: projection list, frame records,
// masks from quartergram and output masks.
#define OCTMULTIQUARTERGRAM_INCLUDE
#include "octmultiquartergram.cc"
namespace quarterfull120{
using namespace quartergram120;
using quartergram120::Datum;
using quartergram120::Traits;
using quartergram120::Source;
using quartergram120::K4;
struct Odd7{
   // Four odd coefficients, each packed into one byte. The two n=4
   // groups are known modulo 32, the other two modulo 16. RKey
   // still uses their reductions modulo 16 to match the signed sum.
   struct Pair{
     RKey key;
     int z;
     int mask;
   };
   using Tuple=array<PTag,4>;
   GR&G;
   map<PTag,vector<Pair>>L;
   static int m16(int q){return q&0x0f0f0f0f;}
   static int m32(int q){return q&0x1f1f1f1f;}
   // Convert sqrt5 times an odd part to radical coordinates,
   // multiplying by sqrt5/5, with 13 inverse to five modulo 32.
   static int J(int q){
      F x{};for(int i=7;i>=1;i-=2){x[i]=q&31;q>>=8;}
      F t=radical(prod(x,2*phi-::one));
      int u=0;for(int i=0;i<4;i++)u=256*u+((13*t[4+i])&31);return u;
   }
   static int v(int t,int i){return (t>>(8*(3-i)))&31;}
   const vector<Pair>&get(PTag d){
       auto[it,f]=L.try_emplace(d);auto&V=it->second;if(!f)return V;
       map<RKey,int>A;
       for(auto&o:G.R.get(d.m,d.n)){
           F z=o.z;if(PTag::value(z)!=d.h)z=(-1)*z;
           if(PTag::value(z)!=d.h)continue;
           for(int u=1;u<16;u+=4){
              int c=0;for(int t=1;t<8;t+=2)c=c*256+((z[t]*u*(1<<d.n/4))&(d.n?31:15));
              A[{o.sig&255,c}]|=1<<(o.sig>>8);
           }
       }
       for(auto&[k,m]:A)V.push_back({{k.fs,m16(k.z)},k.z,m});
       return V;
   }
   struct Hit{
      int p,q;
      bool operator<(const Hit&o)const{return tie(p,q)<tie(o.p,o.q);}
   };
   map<Tuple,map<int,set<Hit>>>B;
   Odd7(GR&G):G(G){}
   const map<int,set<Hit>>&out(Tuple q){
       auto[it,f]=B.try_emplace(q);auto&O=it->second;if(!f)return O;
       auto&V=get(q[0]);auto&a=get(q[1]),&b=get(q[2]),&c=get(q[3]);
       map<RKey,vector<const Pair*>>c2;
       for(auto&r:c)c2[r.key].push_back(&r);
       for(auto&v:V)for(auto&u:a)for(auto&z:b){
          auto p=c2.find(v.key-u.key-z.key);if(p==c2.end())continue;
          for(auto&r:p->second){
             int m=(z.mask|r->mask)&~1;
             if(!(m&2)&&!(__builtin_popcount(m)>1&&z.mask>1&&r->mask>1))continue;
             int a0=J(m32(2*v.z+0x40404040-z.z-r->z));
             int a1=J(m32(z.z+0x20202020-r->z));
             int g=(Par::odd(v.z,0)+Par::odd(u.z,0)+Par::odd(z.z,4)+Par::odd(r->z,4))&0x3333;
             O[g].insert({a0,a1});
          }
       }
       return O;
   }
   bool probe(const Traits&t,const Datum&a,const Datum&b,const Datum&c,K4 e){
      int g=(Par::odd(t.C,0)+Par::odd(a)+Par::odd(b)+Par::odd(c))&0x3333;
      auto&O=out({PTag::make(t.C,0,0),PTag::make(a),PTag::make(b),PTag::make(c)});
      auto pos=O.find(g);assert(pos!=O.end());

      for(auto z:pos->second){
         bool ok=true;
         for(int i=0;i<4;i++){
             int x=b.x[i+2],y=a.x[i+2],p=v(z.p,i),q=v(z.q,i);
             if(x&&(p||q!=16))ok=false;
             if(!x&&y&&p!=16)ok=false;
             if(e[i]==-2&&q)ok=false;
         }
         if(ok)return true;
      }
      return false;
   }
};
// Order of the four types: 2,6,3,7.
struct Filter{
    int bits=0;
    ll total=0;
    const Traits&t;
    Equal E;
    Mix19&J;
    Odd7&O;
    Filter(Par&R,const Traits&t,Mix19&J,Odd7&O):t(t),E(R,t),J(J),O(O){}
    bool accept(const Datum&a,const Datum&b,const Datum&c){
        const Datum *p=&a,*q=&b,*w=&c;
        if(p->n){if(q->n)swap(p,w);else swap(p,q);}
        if(q->n!=4||w->n!=4||p->n)return false;
        if(!E.good(a,b,c))return false;

        bool same=true;
        for(int i=2;i<6;i++)if(q->x[i]!=w->x[i])same=false;
        assert(!same);
        for(int i=2;i<6;i++)assert(t.X[i]==p->x[i]+q->x[i]+w->x[i]);
        if(q->x>w->x)swap(q,w);
        auto d=Mix19::profile(t,*q,*w);
        auto&L=J.angular(d);if(L.empty())return false;
        L19 D(t,*p,*q,*w);
        bool any=false,counted=false;
        for(auto h:L)if(D.test(h)){
            K4 e=J.transform(h);
            int j=0,k=0,s=0,m=0;
            for(int i=0;i<4;i++){
               if(d[1][i]){
                  assert(!d[0][i]&&abs(d[1][i])==1&&d[1][i]==-d[2][i]);
                  assert(e[i]==2||e[i]==1);
                  if(i<2)j++;else k++;
               }else{
                  assert(!d[2][i]);
                  s=8*s+(e[i]+2);
               }
               m+=e[i]==1;
            }
            assert(j==1&&k==1&&(m==0||m==4));
            int type=s==0?0:s==18?1:s==4?2:s==32?3:m==4?4:-1;
            assert(type>=0);
            if(!counted){counted=true;total++;}
            if(type==4||!O.probe(t,*p,*q,*w,e))continue;
            assert(bool(q->x[2])==bool(q->x[4]));
            bits|=1<<type;any=true;
        }
        return any;
    }
};
void run(const char*prefix,const char*src,const char*input,const char*dest){
    Source D(prefix,src);
    ifstream in(input,ios::binary);assert(in);
    ofstream out(dest,ios::binary);assert(out);
    map<int,Odd7>O;map<int,Pools>K;F counts{};Mix19 J;
    set<int> orders,projections;
    ll n=0,rp=0;
    for(int j=0;j<int(D.A.size());j++){
       int v=in.get();assert(v>=0&&v<32);
       int bits=0;
       if(v){
           auto&a=D.A[j];auto&r=D.L.at(a.pos-1);
           assert(mass(r)[5]==8);int e=D.index(j,2);
           Pools&k=K.try_emplace(e,D.R.E[e]).first->second;
           Traits t(r,a,2);Grid G(t,D.system(e,j));
           W2 H(t,G);H.run();Fast z(H,k.G);Filter L(k.P,t,J,O.try_emplace(e,k.G).first->second);
           z.run([&](const Datum&a,const Datum&b,const Datum&c){return L.accept(a,b,c);});
           bits=L.bits;n+=L.total;assert(!(bits&~v));
           for(int i=0;i<5;i++)counts[i]+=(bits>>i)&1;
           if(bits){
               counts[5]++;orders.insert(r.id);projections.insert(a.pos);
               for(auto&[_,u]:z.h)rp+=u;
           }
       }
       out.put(char(bits));
    }
    assert(in.get()==EOF);
    out.close();assert(out);
    cout<<"Matches "<<n<<" "<<rp<<endl;
    for(int b=0;b<4;b++)cout<<"Full "<<b<<" "<<counts[b]<<endl;
    cout<<"Retained "<<counts[5]<<" "<<projections.size()<<" "<<orders.size()<<endl;
}
}
#ifndef OCTMULTIQUARTERFULL_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    quarterfull120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
