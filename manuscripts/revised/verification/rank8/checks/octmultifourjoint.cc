// Joint fourth-power and adjoint congruences, C++17 with assertions.
// Input projection list, base records, then the four-pure records and flags.
// Last two arguments are output records and flags in the same format.
#define OCTMULTIUNEQUAL_INCLUDE
#include "octmultifourparity.cc"
namespace fourjoint120 {
using namespace unequal120;
using unequal120::Restore;
using twins120::Witness;using twins120::Datum;using twins120::Traits;using twins120::idx;
using twins120::Source;using twins120::Low;using twins120::XList;
// Encode the two coefficients mod (1-zeta_8)^2 after removal of 2.
static int residue14(const Mat&C,int g){
    Z d=C[g].inv();int v=0;
    for(int h=1;h<8;h++){
      Z x=C[g^h]*d-Z{1};assert(x.div(2));
      int a=((x.a+x.b+x.c+x.d)>>1)&1,b=((x.b+x.d)>>1)&1;
      v=4*v+2*b+a;
    }
    return v;
}
using Long=uint64_t;
static Long code(int seed){
    Long t=uint64_t(1234567+seed)*0x9e3779b97f4a7c15ULL;
    t=(t^(t>>30))*0xbf58476d1ce4e5b9ULL;
    t=(t^(t>>27))*0x94d049bb133111ebULL;
    return t^(t>>31);
}
struct Block{
   Long parity=0; // Three signed moments indexed by the residue vector.
   const Datum*r;
   int q,p;
   int cost,other,tx,ty,xc;
   bool mismatch;
   Pack a;
   F norm{};
   Block(const Datum&t,int i,int j,const Witness&zero):r(&t),q(i),p(j){
      cost=t.s*t.t[i]*t.t[i]/4;other=t.s*t.t[j]*t.t[j]/4;
      assert(cost>0&&cost<=8);
      tx=t.s*t.t[i]*t.x[i];
      ty=t.s*t.t[j]*t.x[j];
      xc=t.s*t.x[i]*t.x[i];
      mismatch=(t.t[i]+t.t[j])%4;
      for(int q=2;q<=5;q++)norm[q]=t.s*t.t[q]*t.t[q];
      auto y=zero;
      auto C=local_row(t.x);
      for(auto&v:C)v=four120::Pair::shrink(v,t.n);
      int seen=0,c=0;
      for(int g=0;g<8;g++){
         if((seen>>g)&1)continue;
         c++;
         int d=residue14(C,g);
         parity+=code(3*d)*t.t[i]*t.t[i];
         for(int l=2;l<6;l++)if(l!=i&&l!=j){
            int b=label[i]^label[l],m=0;
            for(int z=2;z<6;z++)if(z!=i&&z!=j&&(label[i]^label[z])<b)m++;
            parity+=code(3*d+m+1)*t.t[i]*t.t[l]*sign(b,g);
         }
         for(int h=0;h<8;h++){
            bool ok=true;for(int l=1;l<=7;l++)if(((t.mask>>l)&1)&&sign(l^label[i],h)<0)ok=false;
            if(ok)seen|=1<<(g^h);
         }
         for(int l=0;l<4;l++){
            int w=0;
            for(int b=2;b<6;b++)w+=sign(label[b],g^eps(l))*t.t[b];
            y.point(l,sign(label[i],g)*w*t.t[i]/2,C,g);
         }
      }
      assert(c==t.s);a=Pack(y);
   }
};
struct Half{
   Pack hash;
   int tx=0,ty=0,xc=0,other=0;
   F norm{};
   int len=0;
   int who[4]{};
   bool mismatch=false;
   void add(const Block&r,int j){
       hash=hash+r.a;tx+=r.tx;ty+=r.ty;xc+=r.xc;other+=r.other;norm=norm+r.norm;
       assert(len<4);who[len++]=j;mismatch=mismatch||r.mismatch;
   }
};
struct Link{
   using Key=array<int,8>;
   using IDs=vector<Key>;
   using Main=pair<pair<IDs,Long>,Pack>;
   map<Main,map<IDs,set<uint64_t>>>A;
   void save(IDs c,IDs d,Pack hash,Long g,const set<uint64_t>&v){
      sort(c.begin(),c.end());sort(d.begin(),d.end());
      auto&b=A[{{c,g},hash}][d];b.insert(v.begin(),v.end());
   }
   static int comp(const IDs&u){
      if(u.empty())return 0;
      if(u.size()==1&&u[0][0]==8)return 8;
      for(auto&r:u)if(r[3]==4||r[4]==4)return 2;
      return 4;
   }
};

// Eight fixed tests, one pair per induction index, packed in 7-bit lanes.
using Wide=uint64_t;
struct Choice {
    Extra e;
    Wide hash=0;
};
static constexpr Wide bytes1=0x0101010101010101ULL;
static Wide minus7(Wide a,Wide b){return (a+128*bytes1-b)&(127*bytes1);}
// The inputs have seven bits per byte, even for a six-bit target.
// Subtract with the high bit as guard before reducing modulo 64.
static Wide minus6(Wide a,Wide b){return minus7(a,b)&(63*bytes1);}
static Wide piece(const Fig&t,const Datum*d,const Extra&e,int q,int h=-1){
    Mat C=d?local_row(d->x):t.t.C;
    Mat B[3];B[0]=local_row(e.z);
    int n=d?d->n:0;
    for(int i=0;i<8;i++){
       int u,v;
       if(!d){
          u=16+(16-t.L)*sign(i,4)+sign(i,1)*(16-t.t.b[0])+sign(i,5)*(16-t.t.b[1]);
          v=(i?0:128);for(int j=2;j<6;j++)v-=sign(i,label[j])*t.t.b[j];
       }else{
          u=e.p*sign(i,1)+e.r*sign(i,5);assert(!(u%4));u/=4;if(t.L)u+=sign(i,4)*e.z[6];
          v=0;for(int j=2;j<6;j++)v+=sign(i,label[j])*8*d->t[j];
       }
       B[1][i]=Z{U(u)};B[2][i]=Z{U(v)};
       C[i]=four120::Pair::shrink(C[i],n);
       for(auto&m:B){
          m[i]=four120::Pair::shrink(m[i],n);
          if(!d&&(!t.L || &m!=&B[1]))assert(m[i].div(2));
       }
    }
    static const auto code=[](){
        array<array<U,8>,480>K{};
        U k=741033;
        for(auto&v:K)for(auto&x:v){k=k*1664525+1013904223;x=k>>25;}
        return K;
    }();
    U a[8]={};
    int seen=0;
    for(int i=0;i<8;i++){
       if(d){
          if(seen>>i&1)continue;
          for(int k=0;k<8;k++){
             bool ok=true;
             for(int j=1;j<8;j++)if((d->mask>>j&1)&&sign(label[q]^j,k)<0)ok=false;
             if(ok)seen|=1<<(k^i);
          }
       }else if(h>=0&&sign(h,i)<0)continue;
       // 16 V_{0g} times U_q(Og), or 16V_{0g} on induction
       int w[8];
       for(int k=0;k<4;k++){
         int m=0;
         int h=i^eps(k);
         if(d){
          for(int j=2;j<6;j++)m+=sign(h,label[j])*d->t[j];
          m*=sign(i,label[q])*d->t[q]/2;
         }else{
          m=16*(h==0);
          for(int j=2;j<6;j++)m-=sign(h,label[j])*t.t.b[j]/8;
         }
         w[2*k]=w[2*k+1]=m;
       }
       auto c=C[i].inv();
       Z f[3];for(int j=0;j<3;j++)f[j]=C[i^(1<<j)]*c-Z{U(sign(4,1<<j))};
       int p=0;
       for(auto&b:B){
          if(t.L && &b==&B[1])continue;
          auto inv=c*c.bar()*b[i].bar();
          for(int j=0;j<8;j++){
             auto z=b[i^j]*inv;
             if(!z.div(2))return ~Wide(0);
             auto add=[&](Z m){
                for(U t:{m.a,m.b,m.c,m.d}){
                   auto&v=code[p++];
                   if(t&127)for(int l=0;l<8;l++)a[l]+=U(w[l])*t*v[l];
                }
             };
             add(z*2);add(z*z);
             for(auto&u:f)add(z*u*2);
          }
       }
    }
    Wide s=0;for(auto x:a)s=256*s+(x&127);return s;
}
Wide goal(const Fig&t,int h=-1){
    Extra e;
    for(int i=0;i<6;i++)e.z[i]=2*t.t.Y[i];
    e.z[6]=t.v;e.z[7]=32;
    Wide s=piece(t,nullptr,e,2,h);
    assert(s!=~Wide(0));return h<0?minus6(0,s):minus7(0,2*s&127*bytes1);
}
struct Checker{
    const vector<Block>& L;
    const Fig&t;
    const Low& u;
    map<int,vector<Choice>> M;
    Wide target;
    int i;
    Checker(const vector<Block>&L,const Fig&t,const Low&u,int i):L(L),t(t),u(u),target(goal(t)),i(i){}
    int k[8]{};
    int n=0;
    set<Wide>S;
    bool go(int j,const Fig&z,Wide h){
       if(S.size()==256)return true;
       int r=k[j];
       for(auto&a:M.at(r)){
          auto x=minus7(h,a.hash);
          if(!j&&(x&63*bytes1))continue;
          auto f=z;
          if(!f.apply(*L[r].r,a.e))continue;
          if(!j)S.insert(minus7(target,x));else if(go(j-1,f,x))return true;
       }
       return false;
    }
    bool test(const Half&x,const Half&y){
       S.clear();
       n=0;
       for(auto a:{&x,&y})for(int j=0;j<a->len;j++){
          int r=a->who[j];auto[it,fresh]=M.try_emplace(r);
          if(fresh){
             auto&v=*L[r].r;
             Restore p(u,t,v);
             for(auto&e:p.R){auto y=piece(t,&v,e,i);if(y!=~Wide(0))it->second.push_back({e,y});}
          }
          if(it->second.empty())return false;
          k[n++]=r;
       }
       sort(k,k+n,[&](int i,int j){return M.at(i).size()>M.at(j).size();});
       assert(n>0);go(n-1,t,target);return !S.empty();
    }
};
// A complete list for one of the two half masses.
struct Axis{
   const Axis* X;
   Pack goal;

   AxisPool&Pool;vector<Atom*>atoms;
   using Cid=array<int,8>;
   using Id=vector<Cid>;
   using Hash=pair<Pack,int>;
   vector<Block>L;
   Checker Y;
   vector<Datum>R;
   vector<Half>B;
   map<Hash,vector<int>> M;
   set<Id> alive;
   long long trials=0,yes=0;
   int i,j;
   Pack target;
   const Traits&t;
   Axis(const Traits&t,const Low&u,int i,int j,AxisPool&P,const Fig&F,const Axis*x=nullptr):X(x),Pool(P),Y(L,F,u,i),i(i),j(j),t(t){
      goal.add(Pack(Witness(t,2^label[i==2?j:i])),-2);
      for(int g=1;g<8;g++)assert(residue14(t.C,g)==residue14(t.C,0));
      Witness zero(t,0);
      target=(Pack()-Pack(zero)).half();
      for(auto&v:zero.f)for(auto&w:v)for(int&x:w)x=0;
      for(auto&v:zero.g)for(auto&w:v)for(int&x:w)x=0;
      XList X(t,i);X.generate(u);R.swap(X.rows);
      for(auto&r:R){
         if(r.s==8&&r.t[2]&&r.n)continue;
         if(i==2&&j==4&&r.s==2&&r.mask==6&&r.t[2]==4)continue;
         auto&b=P.get(r,i,j);if(!b.good)continue;atoms.push_back(&b);
         L.emplace_back(r,i,j,zero);
      }
      rec(Half(),0,4);
      for(auto&x:B){
         auto it=M.find({(target-x.hash).half(),t.xt[i]-x.tx});if(it==M.end())continue;
         for(int k:it->second)join(x,B[k]);
      }
   }
   Link plans;
   void save(const Half&x,const Half&y){
      Link::IDs C,D;Long sum=0;
      int q=i==2?j:i;
      for(auto z:{&x,&y})for(int h=0;h<z->len;h++){
         auto&r=*L[z->who[h]].r;sum+=L[z->who[h]].parity;
         int c=color(four120::Space::cv(four120::Pair::shrink(local_row(r.x)[0],r.n)));
         Link::Key X{r.s,r.mask,r.n,abs(r.t[2]),abs(r.t[q]),0,0,c};
         for(int a=2,g=5;a<6;a++)if(a!=2&&a!=q)X[g++]=abs(r.t[a]);
         (r.t[2]&&r.t[q]?C:D).push_back(X);
      }
      if(X){
         sort(C.begin(),C.end());
         auto it=X->plans.A.find({{C,sum},goal-(x.hash+y.hash)});
         if(it==X->plans.A.end())return;
      }
      if(!Y.test(x,y))return;
      plans.save(move(C),move(D),x.hash+y.hash,sum,Y.S);
   }
   void join(const Half&x,const Half&y){
      if(x.len&&y.len&&x.who[0]>y.who[0])return;
      if(x.xc+y.xc>t.xn[i]||x.other+y.other>8)return;
      if(x.other+y.other==8&&x.ty+y.ty!=t.xt[j])return;
      for(int q=2;q<6;q++)if(x.norm[q]+y.norm[q]>t.tn[q])return;
      if(!x.mismatch&&!y.mismatch&&x.other+y.other==8)return;
      ++trials;
      vector<const Atom*>S;for(auto a:{&x,&y})for(int b=0;b<a->len;b++)S.push_back(atoms[a->who[b]]);if(!Pool.yes(S,i))return;

      save(x,y);++yes;
   }
   void rec(Half v,int st,int rem){
      if(rem==0){
         if(v.other<=8&&v.xc<=t.xn[i]){
            M[{v.hash.half(),v.tx}].push_back(B.size());B.push_back(v);
         }
         return;
      }
      for(int k=st;k<(int)L.size();k++){
         auto&r=L[k];int w=r.cost;
         if(w>rem){
             if(w==8&&rem==4&&r.tx==t.xt[i]&&r.a.half()==target){
                Half x;x.add(r,k);join(x,Half());
             }
             continue;
         }
         auto x=v;x.add(r,k);rec(x,k,rem-w);
      }
   }
};
using Shapes=set<array<int,3>>;
Shapes joint(const LowRecord&r,int k,const Traits&t,const Low&u,AxisPool&P){
    Shapes shapes;
    Fig Q(t,r);
    Axis X(t,u,2,k,P,Q);
    if(X.plans.A.empty())return shapes;
    Axis Y(t,u,k,2,P,Q,&X);
    Pack target;target.add(Pack(Witness(t,2^label[k])),-2);
    Wide z=goal(Q,2^label[k]);
    for(auto&[main,L]:X.plans.A){
       auto&[tag,h]=main;auto&[C,v]=tag;
       auto it=Y.plans.A.find({tag,target-h});
       if(it==Y.plans.A.end())continue;
       for(auto&[D,w1]:L)for(auto&[E,w2]:it->second){
          bool du=false;for(auto a:w1)if(w2.count(minus7(z,a))){du=true;break;}
          if(!du)continue;
          bool ok=true,odd=false;
          for(int i:{5,6}){
             int m=0;
             for(const Link::IDs*S:{&C,&D,&E})for(auto&a:*S){
               m+=a[0]*a[i]*a[i];if((a[3]+a[4])%4)odd=true;
             }
             if(m>24)ok=false;
          }
          if(!ok||!odd)continue;
          assert(C.empty()&&D.size()==2);
          assert(label[k]==3||label[k]==6);
          Link::Key desc{4,label[k]==3?60:102,8,2,0,0,0,label[k]==3?1:4};
          for(auto&a:D)assert(a==desc);
          shapes.insert({Link::comp(C),Link::comp(D),Link::comp(E)});
       }
    }
    return shapes;
}
void run(const char*prefix,const char*base,const char*records,const char*flags,
         const char*dst,const char*outflags){
 Source A(prefix,base);List8 W;map<int,AxisPool>B;
 ifstream in(records,ios::binary),bits(flags,ios::binary);assert(in&&bits);
 ofstream out(dst,ios::binary),marks(outflags,ios::binary);assert(out&&marks);
 Signed b;A.A.clear();while(b.read(in))A.A.push_back(b);
 assert(in.eof()&&A.A.size()==14640);
 int total=0,tested[8]{},kept[8]{};
 map<array<int,4>,int> SH;
 set<int>pr,ord;
 set<Basis>lat;
 for(int j=0;j<int(A.A.size());j++){
    auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
    int m=bits.get();assert(m>0&&m<64);
    if(m&16){
       auto b=mass(r);assert(b[2]==16);
       int k=-1;for(int i=3;i<6;i++)if(b[i]==16)k=i;
       assert(k>2);int l=label[k];tested[l]++;
       int e=A.index(j,3);assert(e>=0);
       auto u=A.system(e,j);Traits t(r,a,3);t.tighten(u);
       assert(exact(u,4|(1<<k))<7);
       auto&P=B.try_emplace(e,A.R.E[e],W).first->second;
       auto S=joint(r,k,t,u,P);
       if(S.empty())m-=16;
       else{
          kept[l]++;
          for(auto&a:S)SH[{l,a[0],a[1],a[2]}]++;
       }
    }
    if(!m)continue;
    a.write(out);marks.put(char(m));total++;pr.insert(a.pos);ord.insert(r.id);lat.insert(r.E);
 }
 assert(bits.get()==EOF);
 out.close();marks.close();assert(out&&marks);
 for(int i:{3,6,7})cout<<"Unequal "<<i<<" "<<tested[i]<<" "<<kept[i]<<endl;
 for(auto&[v,n]:SH)cout<<"Shape "<<v[0]<<" "<<v[1]<<v[2]<<v[3]<<" "<<n<<endl;
 cout<<"Ending "<<total<<" "<<pr.size()<<" "<<ord.size()<<" "<<lat.size()<<endl;
}
}
#ifndef OCTMULTIFOURJOINT_INCLUDE
int main(int argc,char**argv){
    assert(argc==7);
    fourjoint120::run(argv[1],argv[2],argv[3],argv[4],argv[5],argv[6]);
}
#endif
