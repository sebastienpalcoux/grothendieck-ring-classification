// Half masses at eight and sixty. Read the octmultihalfentry records.
// C++17. Assertions are part of the verifier.
#define OCTMULTIHALFENTRY_INCLUDE
#include "octmultihalfentry.cc"
namespace quarter120 { namespace joint120 {
// Impose congruences on central dimensions, then take the new dual lattice.
Basis tighten(const Entry&r,int l,int sz){
    static Project p;
    F z=p.get(r.u,0),w=p.get(r.u,1);
    Lattice N(32);
    for(auto v:r.E){
       F x{};for(int i=0;i<8;i++)x[i]=rem2(pairing(v,times2(z,basis[i],32)),32);
       N.add(x);
    }
    assert(dual(scale(orth(N),z,32))==r.E);
    for(int g=1;g<8;g++)if((l>>g)&1)for(int i=0;i<8;i++){
       F t{};for(int j=0;j<8;j++)t[j]=(32/sz)*(basis[j]-act(g,basis[j]))[i];N.add(t);
    }
    auto R=orth(N);
    auto A=scale(R,z,32);
    if(!A.contains(w))return {};
    for(int g=1;g<8;g++)if(!A.contains(act(g,z)))return {};
    return dual(A);
}
// m: contributions forced not to meet induction, scaled by 2^15.
struct Miss{
    int v[4]{};
    void add(const Orbit&y,int n){
        int a=y.a,x=2*y.x[2];
        v[0]+=n*a*a;v[1]+=n*(a+x)*(a+x);v[2]+=n*(a+2*x)*(a+2*x);v[3]+=n*x*x;
    }
    bool good()const{return v[0]<21248&&v[1]<27456&&v[2]<51712&&v[3]<9344;}
};
constexpr int MMoff=114;
using Voff=RowU<MMoff>;
void addr(Voff&v,int ix,Z x,int m){
   v[ix]+=m*x.a;v[ix+1]+=m*x.b;v[ix+2]+=m*x.c;v[ix+3]+=m*x.d;
}
// A necessary linear system using both columns at A_0 and A_1.
struct Off{
   Voff ind[2][2]{};
   const Rows&t;
   map<pair<int,int>,Voff> cols;
   explicit Off(const Rows&t):t(t){
      auto c=t.S.C;for(auto&z:c)z=z.divide(11);
      Coset f(c,2);
      for(int a=0;a<2;a++){
         for(int g=0;g<8;g++){
            int i=2+a*56;
            int k=8*(g==a)-t.B.b2/16*sign(2,g^a)-t.B.b5/16*sign(5,g^a);
            for(int h=1;h<8;h++){
                auto w=f.get(g,h);
                for(int l=0;l<2;l++){
                   int d=-k*sign(l==0?2:5,g);
                   addr(ind[l][a],i,w,2*d);addr(ind[l][a],i+4,w*w,d);
                }
                i+=8;
            }
         }
      }
   }
   Voff col(int j,int g){
      auto[it,newkey]=cols.try_emplace({j,g});
      if(newkey){
         auto&v=it->second;
         const auto&y=t.rows[j];Coset f(y.c,y.n);
         for(int a=0;a<2;a++){
            int i=2+a*56;
            int k=(y.a*sign(2,g^a)+y.b*sign(5,g^a))/64;
            v[a]=k;
            for(int h=1;h<8;h++){
               Z w=f.get(g,h);addr(v,i,w,2*k);addr(v,i+4,w*w,k);i+=8;
            }
         }
      }
      return it->second;
   }
   bool feasible(const map<int,int>&m){
      Tri<MMoff> P(128);
      for(auto [j,n]:m)for(int g=0;g<8;g++)P.add(col(j,g));
      set<pair<int,int>> seen;
      for(auto [j,n]:m)for(int h:{0,1}){
         auto&y=t.rows[j];int u=y.a,v=y.b*sign(5,h);
         if(!seen.insert({u,v}).second)continue;
         Voff w{};
         for(int l=0;l<MMoff;l++){
            int a=l<2?l:(l-2)/56;
            U num=u*ind[0][a][l]+v*ind[1][a][l];assert(!(num%64));
            w[l]=num/64;
         }
         if(P.add(w))return false;
      }
      return true;
   }
};
struct GrData{
    int m=0,n=0,s=0,k=0,c=0;
    bool operator<(const GrData&y)const{return tie(m,n,s,k,c)<tie(y.m,y.n,y.s,y.k,y.c);}
};
// Allowed masks, signatures and contact codes for a group of length s.
struct Sublist{
    const Basis&E;
    map<array<int,3>,vector<GrData>> lists;
    Sublist(const Basis&e):E(e){}
    const vector<GrData>& get(int n,int mask,int s){
        auto[i,add]=lists.try_emplace({n,mask,s});
        if(!add)return i->second;
        set<GrData> out;
        int l=__builtin_ctz(mask);
        for(int d=1;d<256;d+=2){
           if(s*__builtin_popcount(d)!=8)continue;
           bool group=true;
           for(int g=0;g<8;g++)if(d>>g&1)
              for(int h=0;h<8;h++)if((d>>h&1)&&!(d>>(h^g)&1))group=false;
           if(!group)continue;
           int m=0;
           for(int k=1;k<8;k++){
              bool ok=true;
              for(int g=0;g<8;g++)if((d>>g&1)&&sign(l^k,g)<0)ok=false;
              if(ok)m|=1<<k;
           }
           if((mask&m)!=mask)continue;
           for(auto[z,k]:op(E,m,n).zs){
              int c=colour(z,n).code;
              assert(k>=1&&k<=7);
              out.insert({m,n,s,k,(c==163||c==165)?c:0});
           }
        }
        return i->second=vector<GrData>(out.begin(),out.end());
    }
};
struct GrRow{
   int j,s,m,k,c;
};
using Solution=vector<GrRow>;
struct Combination{
   Miss miss{};
   int a=0,b=0;
};
// Eight congruences modulo 32 in the low five bits of each byte.
// The first two are Fourier coefficients. The others use fixed linear
// combinations of the entries of both moments.
using Num=uint64_t;
constexpr Num bit=0x0101010101010101ULL;
Num ad(Num a,Num b){return (a+b)&(31*bit);}
Num rev(Num a){return (32*bit-a)&(31*bit);}
using Sumlist=vector<Num>;
struct Moments{
   const Basis&E;
   explicit Moments(const Basis&e):E(e){}
   using Pre=array<int,7>;
   using Stamp=pair<Pre,Mat>;
   struct Cmp{
      bool operator()(const Stamp&x,const Stamp&y)const{
         return x.first<y.first||(x.first==y.first&&memcmp(&x.second,&y.second,sizeof(Mat))<0);
      }
   };
   map<Stamp,Sumlist,Cmp> data;
   using ListKey=vector<const Sumlist*>;
   struct ListLess{
      bool operator()(const ListKey& a,const ListKey& b)const{
         return lexicographical_compare(a.begin(),a.end(),b.begin(),b.end(),
                                        less<const Sumlist*>{});
      }
   };
   map<ListKey,bool,ListLess> known;

   const Sumlist& get(const Pre&A,Mat c){
       auto [n,m,s,a,b,k,code]=A;
       bool ind=m==255;
       auto[it,add]=data.try_emplace({A,c});
       if(!add)return it->second;
       const auto&o=op(E,m,n);
       F iv[8]{},rp[8]{};
       vector<int> take;set<int> used;
       for(int g=0;g<8;g++){
           int key=ind?g:0;
           if(!ind)for(int l=1;l<=7;l++)if((m>>l&1)&&sign(l^__builtin_ctz(m),g)<0)key|=1<<l;
           if(used.insert(key).second)take.push_back(g);
           F x=Space::cv(c[g]);
           for(int t=0;t<n;t++)x=divide(x);
           assert(res(x)==1);iv[g]=power(residue(x,16),95,16);
           rp[g]=actratio(g,n);
       }
       assert(s%take.size()==0);
       int ct=s/take.size();
       static const auto mult=[](){
           array<array<array<array<array<unsigned,8>,8>,3>,8>,4> m{};
           unsigned v=829601;
           for(auto&a:m)for(auto&b:a)for(auto&c:b)for(auto&d:c)for(auto&e:d){v=1664525*v+1013904223;e=v>>27;}
           return m;
       }();
       int w[8][3]{};
       for(int g:take){
           int i=ind?8*(g==0)-sign(2,g)-sign(5,g):(a*sign(2,g)+b*sign(5,g))/64;
           int j=ind?8*(g==1)-sign(2,g)+sign(5,g):(a*sign(2,g)-b*sign(5,g))/64;
           w[g][0]=ct*i*i;w[g][1]=ct*j*j;w[g][2]=ct*i*j;
       }
       set<Num> ret;
       for(auto [z,sg]:o.zs){
          int cd=colour(z,n).code;if(cd!=163&&cd!=165)cd=0;
          if(sg!=k||cd!=code)continue;
          F r=times2(power(rho,n,64),z,64);
          F ag[8]{},inv[8]{};for(int g=0;g<8;g++){
              ag[g]=times2(rp[g],act(g,z),16);inv[g]=power(ag[g],95,16);
          }
          unsigned x[4][8]{};
          for(int h=0;h<8;h++){
              F sum[4][3]{};
              for(int g:take){
                  F u=times2(ag[g^h],iv[g],16),v=times2(ag[g^h],inv[g],16);
                  F vals[4]={2*u,times2(u,u,32),2*v,times2(v,v,32)};
                  for(int i=0;i<4;i++)for(int l=0;l<3;l++)sum[i][l]=sum[i][l]+w[g][l]*vals[i];
              }
              for(int i=0;i<4;i++)for(int l=0;l<3;l++)for(int d=2;d<8;d++)for(int j=0;j<8;j++)
                  x[i][d]+=mult[i][h][l][d][j]*(sum[i][l][j]&31);
          }
          for(int u=1;u<16;u+=2){
              Num v=0;
              for(int j=2;j<8;j++)v|=Num((u*x[0][j]+u*u*x[1][j]+x[2][j]+x[3][j])&31)<<(8*j);
              assert(ind||((s*a|s*b)%64==0));
              v|=Num((u*(ind?-8:s*a/64)*jet(r,2))&31);
              v|=Num((u*(ind?-8:s*b/64)*jet(r,5))&31)<<8;
              ret.insert(v);
          }
       }
       return it->second=Sumlist(ret.begin(),ret.end());
   }
   bool pass(const Rows&t,const Solution&sol,int beta){
      Mat c=t.S.C;for(auto&z:c)z=z.divide(11);
      vector<const Sumlist*> V{&get({2,255,8,0,0,0,beta},c)};
      for(auto z:sol){
          auto&y=t.rows[z.j];V.push_back(&get({y.n,z.m,z.s,y.a,y.b,z.k,z.c},y.c));
      }
      for(auto p:V)if(p->empty())return false;
      sort(V.begin(),V.end(),[](auto a,auto b){
          return a->size()>b->size()||(a->size()==b->size()&&less<const Sumlist*>()(a,b));});
      auto[it,b]=known.try_emplace(V,false);if(!b)return it->second;
      Sumlist z[2]={{0},{0}};
      for(auto p:V){
          auto&a=z[z[1].size()<z[0].size()];
          assert(a.size()*p->size()<=120000);
          Sumlist x;
          for(auto u:a)for(auto v:*p)x.push_back(ad(u,v));
          sort(x.begin(),x.end());x.erase(unique(x.begin(),x.end()),x.end());a.swap(x);
      }
      for(auto u:z[0])if(binary_search(z[1].begin(),z[1].end(),rev(u)))return it->second=true;
      return false;
   }
};

using RealKey=vector<array<int,6>>;
set<pair<int,RealKey>> seen;
// The sum on disjoint supports would be scalar modulo sixteen.
int scalar(const Basis&E){
    int count=0;
    for(auto&[z,k]:op(E,255,2).zs){
        int co=colour(z,2).code;assert(co==163||co==165);
        F a=times2(times2(actratio(1,2),act(1,z),16),power(z,95,16),16);
        F u=8*a;
        for(int g=0;g<8;g++)if(sign(7,g)>0)u=u+act(g,a);
        bool fail=false;
        for(int j=1;j<8;j++)if(u[j]%16)fail=true;
        assert(fail);++count;
    }
    return count;
}
// Partition copies of each row orbit, allowing both indicator signs.
// Equal data are considered only in nondecreasing index order.
struct GroupSearch{
   Moments&A;
   const Rows&t;
   Sublist&L;
   int work=0;
   Solution sol;
   map<int,int> m;
   int beta;
   int ix;
   GroupSearch(const Rows&t,Sublist&l,int ix,Moments&A):A(A),t(t),L(l),ix(ix){}
   bool solve(){
      if(!A.pass(t,sol,beta))return false;
      map<array<int,5>,int> bags;
      int two=0,plus=0,minus=0;
      for(auto z:sol){
         auto&y=t.rows[z.j];assert(y.a%32==0&&y.b%32==0);
         int j=z.k;
         if(z.k==2){
           two+=z.s*y.a;
           if(y.n==2&&y.a==32&&y.b==32&&z.s==4&&y.size==4){
              if(y.x[2]==8)plus++;
              if(y.x[2]==-8)minus++;
           }
         }
         bags[{y.a/32,y.x[2],y.b/32,j,(z.c==beta)}]+=z.s;
      }
      bool sg=plus==1&&minus==1&&two<512;
      if(sg)for(auto z:sol){
          auto&y=t.rows[z.j];if(z.k==2&&y.n==2&&y.a==32&&y.b==32&&z.s==4&&y.size==4&&abs(y.x[2])==8){
              int ct=0;for(auto p:sol)ct+=int(p.j==z.j);if(ct!=1)sg=false;
          }
      }
      RealKey key;
      for(auto [a,v]:bags)key.push_back({v,a[0],a[1],a[2],a[3],a[4]});
      assert(t.S.a[42]==24576);
      if(sg){
         for(int r:{-8,8})assert((bags.at({1,r,1,2,0})==4));
      }
      seen.insert({sg,key});
      return false;
   }
   bool rec(const Combination&C,int last=-1){
       ++work;assert(work<=4000000);
       if(m.empty())return C.a==0&&C.b==0&&solve();
       auto [j,h]=*m.begin();auto&y=t.rows[j];
       for(int s=y.size;s<=min(8,h*y.size);s*=2){
           int q=s/y.size;
           if(h==q)m.erase(j);else m[j]=h-q;
           auto&V=L.get(y.n,required(y),s);
           for(int l=0;l<int(V.size());l++){
              int z=s*1000+l;if(z<last)continue;
              auto g=V[l];
              Combination D=C;
              if(g.c!=beta)D.miss.add(y,s);
              if(!D.miss.good())continue;
              sol.push_back({j,s,g.m,g.k,g.c});
              int a=g.k==2?y.a*s:0,b=g.k==5?y.b*s:0;
              for(int sg:{1,-1}){
                  D.a=C.a+a*sg;D.b=C.b+b*sg;
                  if(rec(D,h==q?-1:z))return true;
                  if(!(a||b))break;
              }
              sol.pop_back();
           }
           m[j]=h;
       }
       return false;
   }
   bool pass(const map<int,int>&ids){
       for(auto [i,k]:ids)if(t.rows[i].n!=2&&t.rows[i].n!=6&&(t.rows[i].n!=10||k*t.rows[i].size>4))return true;
       m=ids;work=0;
       for(int b:{163,165}){beta=b;if(rec({}))return true;}
       return false;
   }
};

struct ExtraWide:Fit{
    Test&g;
    Cover&f;
    GroupSearch Q;Off offTest;int ix;
    ExtraWide(const Rows&t,Test&g,Cover&f,int ix,Sublist&L,Moments&A):Fit(t),g(g),f(f),Q(t,L,ix,A),offTest(t),ix(ix){lim=40000000;}
    void save(const Node&a)override{
       bool mixed=false,odd=false;
       map<int,int> m;
       for(int i:a.ix){
          auto&y=t.rows[i];++m[i];
          if(y.a&&y.b)mixed=true;
          if((y.a+y.b)%128||(y.a-y.b)%128)odd=true;

       }
       if(!mixed||!odd)return;
       Miss test;
       for(auto [i,h]:m){
          auto&y=t.rows[i];
          int m=y.size*h;
          if(y.n==2&&m<4&&(required(y)&36)==36){
              assert(op(g.E,36,2).zs.empty());return;
          }
          int can=(y.a||y.x[2])&&f.possible(y.n,required(y),m,y.size)?m/2*2:0;
          test.add(y,m-can);
       }
       if(!test.good())return;
       if(!offTest.feasible(m))return;
       assert(!Q.pass(m));
    }
};
void drive(istream&input,ostream&out){
    prepare();six120::C.init();
    auto O=basefour::orders(5,2);
    Vac v(32,Basis{},Gram(32,Basis{},{}),3);
    map<int,G23> C;
    map<Basis,Test> tests;
    map<Basis,Cover> covers;map<Basis,Sublist> lists;map<Basis,Moments> mom;
    Entry r;int ix=0,cnt[2]={},mx=0,total=0,kept=0;
    set<int> positions,orders;
    set<Basis> tightened;int count=0;
    set<Basis> lat;
    while(r.read(input)){
       ++total;
       if(!r.u[26]&&!r.u[48]&&!r.u[50]&&!r.u[52]){
          if(r.u[46]!=32768)continue;
          ++ix;
          auto i=C.find(r.id);
          if(i==C.end())i=C.emplace(r.id,common(O.at(r.id))).first;
          Stable S(r.u,2,v);
          FSpace H(5,S);assert(H.lambda()&&H.gamma());
          Mat c=S.C;for(auto&z:c)z=z.divide(11);
          {
             Rows t(r.u,S,H,i->second,r.E);assert(t.calls<=t.L&&t.div==14);
             auto&g=tests.try_emplace(r.E,r.E).first->second;
             Cover l(g.E);
             auto rows=t.rows;
             for(int j=0;j<2;j++){
                t.rows.clear();
                for(auto&y:rows){
                   if(y.a+y.b!=128||y.a%64)continue;
                   if((y.a!=y.b)!=j)continue;
                   if(measure2(y,c)<8)continue;
                   t.rows.push_back(y);
                }
                Response a(t,g,l);a.lim=800000;a.run();
                assert(!a.pass&&!a.other&&a.work<=a.lim);
                mx=max(mx,a.work);cnt[j]+=a.simple;
             }
          }
          auto E=tighten(r,105,8);assert(E!=Basis{});
          if(tightened.insert(E).second)count+=scalar(E);
          Rows t(r.u,S,H,i->second,E);assert(t.calls<=t.L&&t.div==14);
          vector<Orbit> rows;
          for(auto&y:t.rows){
              if(y.a==128&&y.b==128)continue;
              int low=measure2(y,c);if(low<12)continue;
              Miss test;if(y.n==2)test.add(y,y.size);
              if(test.good())rows.push_back(y);
          }
          t.rows.swap(rows);
          auto&g=tests.try_emplace(E,E).first->second;
          auto&l=covers.try_emplace(E,g.E).first->second;
          auto&L=lists.try_emplace(E,g.E).first->second;
          auto&A=mom.try_emplace(E,g.E).first->second;
          ExtraWide a(t,g,l,ix,L,A);a.run();
          assert(a.work<=a.lim);
          continue;
       }
       r.write(out);++kept;positions.insert(r.position);orders.insert(r.id);lat.insert(r.E);
    }
    assert(input.eof()&&out);
    cout<<"Even "<<ix<<" "<<cnt[0]<<" "<<cnt[1]<<" "<<mx<<endl;
    cout<<"Counts "<<total<<" "<<tightened.size()<<" "<<count<<" "<<seen.size()<<endl;
    cout<<"Left "<<kept<<" "<<positions.size()<<" "<<orders.size()<<" "<<lat.size()<<endl;
    for(auto&[sg,key]:seen){
        cout<<"Shape "<<sg;for(auto&z:key)for(int a:z)cout<<" "<<a;
        cout<<endl;
    }
}
}}
#ifndef OCTMULTIHALFJOINT_INCLUDE
int main(int argc,char**argv){
    assert(argc==3);
    ifstream input(argv[1]);ofstream out(argv[2]);
    assert(input&&out);
    quarter120::joint120::drive(input,out);
}
#endif
