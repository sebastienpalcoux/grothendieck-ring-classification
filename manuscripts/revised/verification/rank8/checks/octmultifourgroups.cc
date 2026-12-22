// Four active modes and a common support at conductor 120.
// C++17 with assertions. Supply split and seven-rows files, then the
// four-avoid records and mask. Last two arguments are the outputs.
#define OCTMULTIFOURJOINT_INCLUDE
#include "octmultifourjoint.cc"
namespace fourgroups120{
using namespace fourjoint120;
using fourjoint120::Block;using fourjoint120::Wide;
using unequal120::Restore;
using twins120::Witness;using twins120::Datum;using twins120::Traits;using twins120::idx;
using twins120::Source;using twins120::Low;using twins120::XList;
struct Comb {
 using Group=const Datum*;
 const Traits&t;const Low&u;int i,k,mask,s,d;
 Fig Q;

 long long stats[5]{};
 // Local ratios first, then the adjoint functions after restoration.
 struct Pair{
   Pack a,b;
   uint64_t g=0;
   Group r;
   Pair(Group r,int i,int k,const Witness&zero):r(r){
      Block X(*r,i,k,zero),Y(*r,k,i,zero);a=X.a;b=Y.a;g=X.parity-Y.parity;
   }
 };
 struct Ab{
     Extra e;
     Wide a,b;
 };
 vector<vector<Ab>>L;
 vector<Datum>R;vector<Pair>V;
 vector<bool> have;
 Pack trg,sel;Wide w,h;
 int live[5]{};
 vector<array<Datum,4>> recs;

 bool add(int z){
     auto&r=R[z];if(have[z])return !L[z].empty();
     have[z]=true;
     Restore D(u,Q,r);
     for(auto&e:D.R){
       auto a=piece(Q,&r,e,i),b=piece(Q,&r,e,k);
       if(a!=~Wide(0)&&b!=~Wide(0))L[z].push_back({e,a,b});
     }
     return !L[z].empty();
 }
 bool search(int p,const Fig&f,Wide a,Wide b){
     int v=live[p];
     for(auto&e:L[v]){
       auto r=minus7(a,e.a),s=minus7(b,e.b);
       if(!p){
          // r and s are the two remaining targets modulo 128.
          // Each is zero modulo 64. Their sum encodes the common test.
          if((r|s)&(63*bytes1))continue;
          if(minus7(2*w,h)!=minus7(r,minus7(0,s)))continue;
       }
       Fig n=f;
       if(n.apply(R[v],e.e)&&(!p||search(p-1,n,r,s)))return true;
     }
     return false;
 }
 void done(){
    ++stats[0];
    Pack a,b;uint64_t g=0;
    for(int p=0;p<d;p++){
      auto&q=V[live[p]];
      a=a+q.a;b=b+q.b;g+=q.g;
    }
    if(!(a.half()==trg)||!(b.half()==trg)||!(a+b==sel))return;
    ++stats[1];
    if(g)return;
    ++stats[2];
    for(int p=0;p<d;p++)if(!add(live[p]))return;
    ++stats[3];
    if(!search(d-1,Q,w,w))return;
    ++stats[4];
    array<Datum,4>B{};for(int p=0;p<d;p++)B[p]=R[live[p]];recs.push_back(B);
 }
 void go(int a,int p,F rem){
    if(p==d){
       if(!rem[6]&&!rem[7])done();
       return;
    }
    for(int z=a;z<int(V.size());z++){
       auto&r=R[z];auto v=rem;bool ok=true;
       for(int b=2;b<6;b++)if((v[b]-=r.t[b]*r.t[b]*s)<0)ok=false;
       if((v[0]-=r.x[i]*r.x[i]*s)<0||(v[1]-=r.x[k]*r.x[k]*s)<0||!ok)continue;
       v[6]-=s*r.t[i]*r.x[i];v[7]-=s*r.t[k]*r.x[k];
       live[p]=z;go(z,p+1,v);
    }
 }
 Comb(const Traits&t,const Low&u,int k,int m,int s,const LowRecord&r):t(t),u(u),i(2),k(k),mask(m),s(s),d(8/s),Q(t,r){
    int j=label[k]^2;
    sel.add(Pack(Witness(t,j)),-2);
    w=goal(Q);h=goal(Q,j);
    for(int g=1;g<8;g++)assert(residue14(t.C,g)==residue14(t.C,0));
    Witness zero(t,0);
    trg=(Pack()-Pack(zero)).half();
    for(auto&v:zero.f)for(auto&w:v)for(int&x:w)x=0;
    for(auto&v:zero.g)for(auto&w:v)for(int&x:w)x=0;
    XList X(t,2);X.begin(u,m,s);
    for(auto&x:X.rows)if(x.t[2]==2&&abs(x.t[k])==2&&(m==204||s==2?x.n==10:x.n%4==0))R.push_back(x);
    for(auto&r:R)V.emplace_back(&r,2,k,zero);L.resize(R.size());have.resize(R.size());
    F rem=t.tn;rem[0]=t.xn[2];rem[1]=t.xn[k];rem[6]=t.xt[2];rem[7]=t.xt[k];
    go(0,0,rem);
 }
};
// Simultaneous radical, indicator and leading-term conditions.
struct Filter{
    Banks&B;int k,l,mask;
    using Tag=array<int,6>;
    map<array<int,3>,set<Tag>> tags;
    map<array<int,6>,set<array<int,6>>>cache;
    Filter(Banks&B,int k):B(B),k(k),l(label[k]),mask(k==4?60:102){}
    static int c(const Datum&r){
       return color(four120::Space::cv(four120::Pair::shrink(local_row(r.x)[0],r.n)));
    }
    auto& get(const Datum&r){
       int col=c(r);auto[it,fresh]=tags.try_emplace(array<int,3>{r.n,col,r.t[k]});
       auto&Q=it->second;if(fresh){
          for(auto&u:B.get(r.mask,r.n))if(u.c==col){
             for(int a=1;a<32;a+=2){
                Q.insert({u.k,u.type,u.leading,a*u.j[4]&31,a*u.j[idx[l]]*signum(r.t[k])&31,r.n});
             }
          }
       }
       return Q;
    }
    auto& test(const Datum&r,const Datum&s){
       auto[it,fresh]=cache.try_emplace(array<int,6>{r.n,c(r),r.t[k],s.n,c(s),s.t[k]});
       auto&Q=it->second;if(fresh){
          int m=(!r.n||!s.n)?15:31;
          set<pair<int,int>>T;
          for(auto&v:B.get(0,0))T.emplace(2*v.j[4]&m,2*v.j[idx[l]]&m);
          for(auto&a:get(r))for(auto&b:get(s)){
             if(!a[2]&&!b[2])continue;
             if((a[0]==2)!=(b[0]==2)||(a[0]==l)!=(b[0]==l))continue;
             if(!T.count({(a[3]+b[3])&m,(a[4]+b[4])&m}))continue;
             Q.insert({a[0],b[0],a[1],b[1],a[2],b[2]});
          }
       }
       return Q;
    }
};

void run(const char*prefix,const char*base,const char*records,const char*flags,
         const char*dest,const char*outbits){
 Source A(prefix,base);
 ifstream f(records,ios::binary),bits(flags,ios::binary);assert(f&&bits);
 A.A.clear();Signed s;while(s.read(f))A.A.push_back(s);
 assert(f.eof()&&A.A.size()==13484);
 ofstream dst(dest,ios::binary),marks(outbits,ios::binary);assert(dst&&marks);
 map<int,Banks>B;map<pair<int,int>,Filter>M;
 map<int,array<int,7>> counts;
 map<int,int>pairs;
 set<int>pro,ord,pro1,ord1;
 set<Basis>L,L1;
 int n=0,hits=0;
 for(int j=0;j<int(A.A.size());j++){
   int fl=bits.get();assert(fl>0&&fl<=32);
   auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
   if(fl!=32){
      assert((fl&14)==fl);
      auto b=mass(r);int k=-1;for(int i=3;i<6;i++)if(b[i]==16)k=i;
      assert(k==3||k==4);int l=label[k],e=A.index(j,3);assert(e>=0);
      auto&P=B.try_emplace(e,A.R.E[e]).first->second;
      auto u=A.system(e,j);Traits t(r,a,3);t.tighten(u);
      assert(!r.p[7]);
      System::Row p{};p[16]=p[14+k]=u.m/128;u.T.add(p);
      int left=0;
      for(int id:{2,4,8})if(fl&id){
          int m=id==2?204:id==4?(l==3?60:102):(l==3?12:68);
          auto&c=counts[m];c[0]++;
          Comb X(t,u,k,m,id==8?2:4,r);
          for(int i=0;i<5;i++)if(X.stats[i])c[1+i]++;
          if(X.recs.empty())continue;
          assert(id==4);
          Filter&F=M.try_emplace({e,k},P,k).first->second;
          set<int> sig;
          for(auto&v:X.recs){
             auto&D=F.test(v[0],v[1]);
             if(D.empty())continue;
             assert(l==3&&m==60);
             for(int i=0;i<2;i++)assert(!v[i].x[2]&&!v[i].x[4]);
             for(auto&z:D){
                int i=min(z[0],z[1]),j=max(z[0],z[1]);
                assert((i==4||i==5)&&j==5);
                sig.insert(10*i+j);
             }
          }
          if(!sig.empty()){left|=id;c[6]++;for(int i:sig)pairs[i]++;}
      }
      if(!left)continue;
      assert(left==4);fl=left;
      hits++;pro1.insert(a.pos);ord1.insert(r.id);L1.insert(r.E);
   }
   a.write(dst);marks.put(char(fl));n++;pro.insert(a.pos);ord.insert(r.id);L.insert(r.E);
 }
 assert(bits.get()==EOF);dst.close();marks.close();assert(dst&&marks);
 for(auto&[k,v]:counts){cout<<"Mask "<<k;for(int i:v)cout<<" "<<i;cout<<endl;}
 for(auto&[k,v]:pairs)cout<<"Signs "<<k<<" "<<v<<endl;
 cout<<"Common "<<hits<<" "<<pro1.size()<<" "<<ord1.size()<<" "<<L1.size()<<endl;
 cout<<"Total "<<n<<" "<<pro.size()<<" "<<ord.size()<<" "<<L.size()<<endl;
}
}
#ifndef OCTMULTIFOURGROUPS_INCLUDE
int main(int argc,char**argv){
    assert(argc==7);
    fourgroups120::run(argv[1],argv[2],argv[3],argv[4],argv[5],argv[6]);
}
#endif
