#define OCT60_PACK_EXTRA
#include "oct60pack.cc"
namespace cross {
using namespace gg;
using pack::eta;using pack::Coord;
using low::Row;
using Pair=Vec<11>;
using Quad=Vec<4>;
using pack::divisible;
void verify_q(const Basis& H,bool first){
   int n=0;
   assert(index2(H)==20&&degree(H)==1);
   assert(contains(H,2*(2*phi-one)));
   for(auto [i,z] : ::U){
      if((i>>8)&1)continue;
      while(residue(z)!=one)z=z*generator;
      auto check=[&](auto& self,F a,int t)->void{
         if(!test(H,a,2<<t))return;
         if(t==5){
            assert(i==1791);
            F b=a-expand(a,G[4]);
            assert(!divisible(b+expand(b,G[1]),32));
            if(first)assert(divisible(a-expand(a,G[2]),4));
            n++;
            return;
         }
         for(F u:lifts[t])self(self,a*u,t+1);
      };
      check(check,z,1);
   }
   assert(n==8192);
}
// For each row with CW=0 we have X=(a,b,-a,-b).
void off(const Basis& H){
   // First use the even basis vector at index two.
   int n=0;
   for(int a=0;a<16;a++)for(int b=0;b<16;b++){
      Quad x={a,b,-a,-b};
      F z{};
      for(int j=0;j<4;j++)z=z+2*x[j]*expand(H[2],G[2*j]);
      if(!divisible(z,64))continue;
      assert(!rem(a|b,4));
      for(int m=0;m<4096;m++){
         Quad y{};
         for(int j=0;j<4;j++)y[j]=m>>(3*j)&7;
         auto ok=[&](const F& v){
            F r{},u{};
            for(int j=0;j<4;j++){
               F l=expand(v,G[2*j]),k=expand(v,G[2*j+1]);
               r=r+x[j]*(l+k);
               u=u+y[j]*(l-k);
            }
            return divisible(r+s*u,64)&&divisible(2*u,64);
         };
         if(!ok(H[1])||!ok(H[4])||!ok(H[7]))continue;
         // Equal valuations, truncated at 2 on the scaled entries.
         int d=y[0]&-y[0];
         if(!d||d>4)d=4;
         bool pass=true;
         for(int u:y)if((u%4==0?4:u%2?1:2)!=d)pass=false;
         if(!pass)continue;
         for(int u:y)assert(u%2==0&&rem(u-y[0],4)==0);
         n++;
      }
   }
   assert(n>0);
}
// L is the trace-zero part of 64 (sum g H)^vee, plus 8 O.
void signclasses(const Basis& H, Basis units){
    vector<F> A={x,mon(3),mon(5),mon(7),F{7,0,-4},F{0,0,-3,0,1},F{0,0,-73,0,0,0,7}};
    for(auto& g:G)for(F a:H){
       a=expand(a,g);
       int i=-1,k=64;
       F t{};
       for(int j=0;j<7;j++){
          int v=t[j]=rem(pairing(a,A[j]),64);
          if(v&&(v&-v)<k){i=j;k=v&-v;}
       }
       if(i<0)continue;
       F w=invodd(t[i]/k)*A[i];
       for(int j=0;j<7;j++)if(j!=i)A[j]=A[j]-(t[j]/k)*w;
       A[i]=(64/k)*w;
    }
    for(int j=0;j<8;j++)A.push_back(mon(j,8));
    Basis L=hnf(A);
    set<int> codes;
    for(int i=0;i<512;i++){
       F e=one;
       for(int k=0;k<7;k++)if(i>>k&1)e=e*units[k];
       if(i&128)e=e*s;
       if(i&256)e=e*F{0,-3,0,1};
       while(residue(e)!=one)e=e*generator;
       for(auto a:lifts[1])for(auto b:lifts[2]){
           F z=e*a*b;
           if(divisible(z-expand(z,G[2]),4)&&contains(L,z))codes.insert(i);
       }
    }
    assert((codes==set<int>{263,511}));
}
void odd(const Gs& w){
    F a=pack::order(0,1)[2];a=expand(a*a,G[3]);
    F r{};
    for(int i=0;i<8;i++)r=r+w[i].a*expand(a,G[i]);
    assert(divisible(r-64*one,128));
}
using Signature=Vec<256>;
struct Detail {
    Signature f{};
    Vec<128> extra{};
};
// 2 CW is integral, k at the row Z. The second matrix can
// incorporate the contribution of V on induction.
void add(Detail& s,const Gs& c,int k,int w=0,const Gs* v=nullptr){
   for(int j=1;j<8;j++){
      Ga q=pack::quot(c[j],c[0],512),p=(q*q).red(512);
      for(int i=0;i<8;i++){
         int l=2*(8*i+j);
         Ga a=c[i]*q, b=c[i]*p*k;
         if(v)b=b-(*v)[i]*q*(2*(1+w));
         s.f[l]=rem(s.f[l]+2*a.a*k,512);
         s.f[l+1]=rem(s.f[l+1]+2*a.b*k,512);
         s.f[l+128]=rem(s.f[l+128]+b.a,512);
         s.f[l+129]=rem(s.f[l+129]+b.b,512);
         s.extra[l]=rem(s.extra[l]+w*a.a,64);
         s.extra[l+1]=rem(s.extra[l+1]+w*a.b,64);
      }
   }
}
Detail induction(const Gs& c,const Gs& v,int r){
   Detail a{};
   for(int i=0;i<8;i++){
      auto w=pack::translate(v,i);
      add(a,pack::translate(c,i),2+r*eta(i),eta(i),&w);
   }
   return a;
}
Signature sum(Signature a,const Signature& b){
    for(int i=0;i<256;i++)a[i]=rem(a[i]+b[i],512);
    return a;
}
bool passes(const Signature& A,const Signature& B,const Detail& I,bool extra){
    for(int i=0;i<256;i++){
        if(rem(A[i]+B[i]+I.f[i],512))return false;
        if(extra&&i<128&&rem(B[i]-2*I.extra[i],128))return false;
    }
    return true;
}
int val(const Gs& c){
   Ga b{};for(int i=0;i<8;i++)b=b+c[i]*eta(i);
   assert(!b.b&&b.a%32==0);
   return b.a/32;
}
vector<Orbit> candidates(const Basis&H){
   Rows<7>a;
   for(auto v:H){
      auto u=low::feature(v),w=low::feature(gg::act(2,v));
      for(int i=0;i<8;i++)a.push_back({u[i][0],w[i][0],u[i][1],u[i][2],u[i][3],w[i][3],u[i][4]});
   }
   echelon(a,7,mod);
   vector<Orbit> V;
   Coord x{};
   const D5 maxima={4096,6144,2048,2048,2048};
   for(int m:{1,2,4,8}){
     auto visit=[&](auto&self,int i)->void{
        if(i<0){
           auto o=gg::orbit(x);
           if(int(o.rows.size())==m&&gg::below(o.cost,maxima)){
              for(auto&w:o.rows)assert(val(w));
              V.push_back(o);
           }
           return;
        }
        int b=a[i][i],u=0;
        for(int j=i+1;j<7;j++)u-=x[j]*a[i][j];
        u=rem(u,128);
        if(u%b)return;
        int step=max(1,128/b);
        const int id[7]={0,0,1,2,3,3,4};
        int top=maxima[id[i]]/m;
        // The sign on the stabilizer must agree with eta.
        if(m==1&&i!=2)top=0;
        if(m==2&&(id[i]==0||id[i]==3))top=0;
        if(i==0||i==4)top-=x[i+1]*x[i+1];
        int l=0;while((l+1)*(l+1)<=top)l++;
        for(x[i]=-l+rem(u/b+l,step);x[i]<=l;x[i]+=step){
           if(i==2&&(!x[i]||x[i]%16))continue;
           self(self,i-1);
        }
     };
     visit(visit,6);
   }
   return V;
}
// An item stores a common residue class and its possible C-orbits.
struct Atom {
   int cost;
   Signature f;
   vector<const Orbit*> M;
   bool regular=true,pure=true;
   int min15=10000;
   void collect(const Orbit& o){
        M.push_back(&o);
        for(auto& c:o.rows){
           regular&=o.rows.size()==8&&abs(val(c))==1;
           for(int i=0;i<8;i++)pure&=c[i].a==4*val(c)*eta(i)&&!c[i].b;
        }
        min15=min(min15,o.cost[0]);
   }
};
struct Pack {
  Signature f;
  vector<int> a;
  int low;
};
using Block=array<Gs,8>;
struct SignatureData {
    int r,t;
    Detail D;
    bool operator<(const SignatureData& q) const{
       if(r!=q.r)return r<q.r;
       if(t!=q.t)return t<q.t;
       if(D.f!=q.D.f)return D.f<q.D.f;
       return D.extra<q.D.extra;
    }
};
struct Term {
   int y;
   const Atom* a;
};
using Form7=Vec<7>;
struct Mod512 {
   array<Form7,6> pivot{};
   bool add(Form7 v){
      for(int i=0;i<6;i++){
         if(!(v[i]=rem(v[i],512)))continue;
         int d=v[i]&-v[i];
         auto& p=pivot[i];
         int t=p[i];
         if(!t||d<t){
            int u=rem(invodd(v[i]/d),512);
            for(int j=i;j<7;j++)v[j]=rem(v[j]*u,512);
            swap(v,p);
            if(!t){
                if(d==1)return true;
                for(int j=i+1;j<7;j++)v[j]=rem(p[j]*(512/d),512);
                continue;
            }
         }
         int a=v[i]/p[i];
         for(int j=i+1;j<7;j++)v[j]=rem(v[j]-a*p[j],512);
      }
      return !rem(v[6],512);
   }
   bool forces(Form7 v)const{
      for(int i=0;i<6;i++){
         if(!(v[i]=rem(v[i],512)))continue;
         auto& p=pivot[i];if(!p[i]||v[i]%p[i])return false;
         int a=v[i]/p[i];
         for(int j=i+1;j<7;j++)v[j]=rem(v[j]-a*p[j],512);
      }
      return !rem(v[6],512);
   }
};
Counts diag{};
int tag(const Gs& c){
   int x=rem(c[0].b-c[2].b,4);
   for(int g=0;g<8;g++){
      assert(c[g].a%4==0);
      assert((c[g].a-c[(g+4)%8].a)%8==0);
      assert(c[g].b%2!=0);
      assert(rem(c[g].b-c[(g+2)%8].b,4)==x);
   }
   return x;
}
bool beta(const Gs& c,const Orbit& o,int r,bool pos,bool second){
    // pos means K on +1. Orientation of K makes 2CW equal eta on K.
    Block u,v;
    Gs w=o.rows[0];int l=val(w);assert(abs(l)==1);
    for(auto& t:w)t=t*l;
    for(int g=0;g<8;g++){
       u[g]=pack::translate(c,g);v[g]=pack::translate(w,g);
       assert(val(v[g])==eta(g));
    }
    Mod512 m;
    for(int n=1;n<=(pos?2:1);n++){
       for(int j=1;j<8;j++){
          Gs a,b;
          for(int g=0;g<8;g++){
             Ga x=pack::quot(u[g][j],u[g][0],512);
             Ga y=pack::quot(v[g][j],v[g][0],512);
             if(n==1){
                a[g]=(x-Ga{eta(j),0})*(2*(2+r*eta(g)));
                b[g]=(y-Ga{eta(j),0})*(2*eta(g));
             }else{
                a[g]=(x*x-Ga{1,0}).red(512)*eta(g);
                b[g]=(y*y-Ga{1,0}).red(512)*(-eta(g));
             }
          }
          for(int i=0;i<8;i++){
             if(n==2){
                Ga h{};
                for(int g=0;g<8;g++)h=h+u[g][i]*a[g]+v[g][i]*b[g];
                if(!h.zero(512)){diag[0]++;return false;}
             }
             Form7 x{},y{};
             Ga h{};
             for(int g=0;g<8;g++){
                h=h+v[i][g]*a[g];
                int k=dd[i][g],z=k/2==3?1:k/2,e=k%2?-1:1;
                x[z]+=b[g].a;x[z+3]-=e*b[g].b;
                y[z]+=b[g].b;y[z+3]+=e*b[g].a;
             }
             x[6]=h.a;y[6]=h.b;
             if(!m.add(x)||!m.add(y)){diag[1]++;return false;}
          }
       }
    }
    assert(!second);
    int d=pos?8:16;
    assert(m.forces({d,-2*d,d,0,0,0,-16*d}));
    diag[4]++;
    assert(tag(c)==tag(w));
    if(pos&&c[0].a==24){
       int x=w[0].a-w[4].a,y=w[2].a-w[6].a;
       assert(x*x+y*y==64);
       Ga h{};
       for(int g=0;g<8;g++){
          auto f=pack::quot(u[g][2],u[g][0],128);
          assert(rem(f.b,8)==4);
          f=(f*f).red(128);
          h=h+w[g]*(f*f-Ga{1,0});
       }
       assert(h.zero(128));
    }
    return true;
}
struct Data {
  vector<Orbit> items;
  vector<Atom> atoms;
  vector<Pack> packs[7];

  Data(const Basis& H):items(candidates(H)){
     for(auto& o:items){
        Detail d{};
        for(auto& c:o.rows)add(d,c,val(c));
        assert(o.cost[1]%1024==0);
        int k=o.cost[1]/1024;
        bool seen=false;
        for(auto& a:atoms)if(a.cost==k&&a.f==d.f){a.collect(o);seen=true;break;}
        if(!seen){atoms.push_back({k,d.f,{}});atoms.back().collect(o);}
     }
     auto rec=[&](auto&self,int l,int k,Pack p)->void{
        packs[k].push_back(p);
        for(int i=l;i<int(atoms.size());i++){
           auto& a=atoms[i];
           if(k+a.cost>6||p.low+a.min15>4096)continue;
           Pack q=p;q.f=sum(p.f,a.f);q.a.push_back(i);q.low+=a.min15;
           self(self,i,k+a.cost,q);
        }
     };
     rec(rec,0,0,{});
     cout<<items.size()<<" "<<atoms.size()<<" "<<packs[2].size()<<" "<<packs[4].size()<<" "<<packs[6].size()<<"\n";
  }
  set<Vec<18>> checked;
  map<SignatureData,vector<Term>> table;
  void survey(const Gs& c,const Gs& v,int r,int t,int h){
      auto d=induction(c,v,r);
      auto [it,fresh]=table.emplace(SignatureData{r,t,d},vector<Term>{});
      // t encodes the two 15 bounds.
      int cap0=t/8192,cap1=t%8192;
      if(fresh){
         for(auto&J:packs[r>0?4:0])if(J.low<=cap0)
         for(auto&H:packs[r>0?2:6])if(H.low<=cap1&&passes(J.f,H.f,d,r>0)){
             int k=0;
             for(int pos=0;pos<=1;pos++)for(int i:(pos?J:H).a){
                auto& l=atoms[i];
                if(l.regular){k++;it->second.push_back({pos,&l});}
                else {
                    assert(l.pure);
                    for(auto o:l.M)for(auto& c:o->rows)
                        assert(val(c)%2==0&&abs(val(c))<=4);
                }
             }
             assert(k==1);
         }
      }
      for(auto [pos,a]:it->second)for(auto o:a->M){
          if(o->cost[0]>(pos?cap0:cap1))continue;
          Vec<18> key{};
          auto& w=o->rows[0];
          for(int j=0;j<4;j++){
             key[j]=c[2*j].a;key[j+4]=c[2*j].b;
             key[j+8]=w[2*j].a;key[j+12]=w[2*j].b;
          }
          key[16]=pos;key[17]=cap1;
          if(!checked.insert(key).second)continue;
          diag[5]++;
          if(!pos&&!(r<0&&cap1==1024)){
             assert(!h);
             odd(w);diag[6]++;continue;
          }
          if(beta(c,*o,r,pos,h)){
             diag[pos?7:8]++;
          }
      }
  }
};
struct Pass {
  Eq a;
  Counts n{};
  int local=0;
  set<Pair> rows;
  set<Energy> keys;
  Z z{};
  Regular w;
  Pass(Basis H):a(equations(H)){z[X]=P;}
  bool acceptsrow(int l){
     ll t=0;
     for(int k=l;k<31;k++)t+=ll(a[l][k])*z[k];
     return rem(t,M)==0;
  }
  void visit(int l){
     if(l==19)n[1]++;
     if(l==9){
       n[2]++;
       for(int d=0;d<5;d++)z[T+d]=maxT(d,z[V+d],z[N+d],z[B+d]);
       for(auto& c:cuts[2])if(c.excludes(z))return;
       n[3]++; local=0;
     }
     if(l==4){
        n[4]++;
        for(auto& c:cuts[2])if(c.excludes(z))return;
        n[5]++;
        if(!local){assert(w.setup(z,6));local=w.induction()?1:2;}
        if(local==1)return;
        n[6]++;
        Pair p{};
        for(int j=0;j<10;j++)p[j]=z[20+j]/128;
        assert(z[T]%128==0);
        p[10]=z[5]/128;
        rows.insert(p);
        assert(z[T+1]==P&&z[V+1]==P);
        if(z[R+1]>0||z[T]==P/2)keys.insert(profile(2,z));
        return;
     }
     int d=l%5;
     ll u=0;for(int k=l+1;k<31;k++)u-=ll(a[l][k])*z[k];
     int b=a[l][l],t=rem(u,M);
     if(t%b)return;
     int step=M/b;
     int low=-P,hi=P,r=z[R+d],v=z[V+d],n=z[N+d];
     if(l>=B){}else if(l>=N){
        low=d<2?2*(2*max({r,-2*r,v})-v)-P:2*abs(v)-P;
        hi=d<2?P:P-4*abs(r);
        low+=abs(z[B+d]);hi-=abs(z[B+d]);
     }else{
        low=minT(d,r,v,n);hi=maxT(d,v,n,z[B+d]);
     }
     for(z[l]=low+rem(t/b-low,step);z[l]<=hi;z[l]+=step){
        if(l>=N&&l<B){
           int x=z[l];if(minT(d,r,v,x)>maxT(d,v,x,z[B+d]))continue;
        }
        visit(l-1);
     }
  }
  void test(Row r,Row v){
     for(int i=0;i<5;i++){z[R+i]=128*r[i];z[V+i]=128*v[i];}
     n[0]++;for(int l=30;l>=20;l--)if(!acceptsrow(l))return;
     visit(19);
  }
};
void run(int j,Basis units){
 Basis H=pack::order(j,1-j);
 verify_q(H,!j);
 if(!j){off(H);signclasses(H,units);}
 auto u=low::equations(H);
 Pass p(H);
 Row lo={-32,-32,-32,-32,-32}, hi={64,64,32,32,32};
 low::enumerate(u,lo,hi,nullptr,[&](const Row&r){
     if(!low::vacuum(r,20)||r[1]==64||r[0]==-32||r[0]==64)return;
     Row l,t;
     for(int i=0;i<2;i++){l[i]=2*max(r[i],-2*r[i])-64;t[i]=64;}
     for(int i=2;i<5;i++){t[i]=64-2*abs(r[i]);l[i]=-t[i];}
     low::enumerate(u,l,t,&r,[&](const Row&v){
        if(v[0]==-64)return;
        p.test(r,v);
     });
 });
 cout<<j;for(int i=0;i<=6;i++)cout<<" "<<p.n[i];cout<<" "<<p.rows.size()<<endl;
 diag={};
 Data d(H);
 set<Vec<3>> styles;
 for(const auto& q:p.rows){
     Row a,b;
     for(int i=0;i<5;i++){a[i]=q[i];b[i]=q[5+i];}
     int r=a[1]/32;
     assert(abs(a[1])==32&&b[1]==64);
     styles.insert({q[10],a[0],a[1]});
     assert(b[0]==(j?0:32));
     int c=64*(q[10]+a[0])-2*a[0]*a[0],t=64*(q[10]-a[0]);
     assert(c>=0&&t>=0&&c<=3584&&t<=4096);
     auto w=pack::row(a),v=pack::row(b);
     tag(w);
     assert(v[0].norm()%2==0);
     d.survey(w,v,r,8192*c+t,j);
 }
 if(!j)assert((styles==set<Vec<3>>{{32,16,-32},{48,-16,-32},{48,16,-32},{48,48,-32},{48,16,32},{48,48,32}}));
 else assert((styles==set<Vec<3>>{{32,0,-32},{32,32,-32},{32,32,32}}));
 cout<<d.table.size();for(auto x:diag)cout<<" "<<x;cout<<endl;
 if(!j){
    cout<<p.keys.size()<<"\n";
    for(auto q:p.keys){
       for(int i=1;i<13;i++){assert(q[i]%8==0);cout<<q[i]/8<<" ";}cout<<"\n";
    }
 }
}
}
int main(){
  for(int j=0;j<7;j++)for(int& a:fu[j])cin>>a;
  for(int j=0;j<10;j++){
     int k;cin>>k;
     for(int& a:U[k])cin>>a;
  }
  assert(cin&&U.size()==10);
  Basis units=fu;
  setup();gg::field();gg::setupstable();gg::inputs();
  for(int j=0;j<=1;j++)cross::run(j,units);
}
