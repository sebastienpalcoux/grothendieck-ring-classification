// Restoring the three local rows and matching their two supports.
// C++17 with assertions. Input: the split catalog, signed lifts and flags
// of octmultipairmixed. Outputs: retained lifts and flags.
#define OCTMULTIPAIRMIXED_INCLUDE
#include "octmultipairmixed.cc"
namespace liftpair120{
using namespace full120;
using full120::Obj;
using pairwhole120::Tag;
using syst=saturate120::Gram;
bool sub(syst& a,int s,int x,int z,int u){
   a.xx-=s*x*x;a.zz-=s*z*z;a.uu-=s*u*u;
   a.xz-=s*x*z;a.xu-=s*x*u;a.zu-=s*z*u;
   auto [p,q,r,k,l,m]=a;
   if(min({p,k,m})<0||p*k<q*q||p*m<r*r||k*m<l*l)return false;
   return ll(p)*k*m+2ll*q*r*l>=ll(p)*l*l+ll(k)*r*r+ll(m)*q*q;
}
struct Row{
   F x{},z{},u{};
   int s=0;
   bool ok(Matrix&M)const{
      for(int k=0;k<7;k++)if(!sub(M[k],s,x[k],z[k],u[k]))return false;
      return true;
   }
};
// Restore u_60,u_12 and five z values in reverse pivot order.
struct Restore{
   array<int,21> tags{},at{},val{};
   static constexpr int mod=System::m;
   Tri<21> A{mod};
   Restore(const System&u,int m,int k,int l){
      int p=0;
      auto add=[&](int j){tags[p]=j;at[j]=p++;};
      for(int j:{13,7,8,k+7,l+7,14,15})add(j);
      for(int j=2;j<6;j++)if(j!=k&&j!=l)add(j+7);
      for(int j=16;j<21;j++)add(j);
      for(int j=0;j<7;j++)add(j);
      assert(p==21);
      auto B=u;
      for(int i=0;i<7;i++)if(!(m>>label[i]&1))
         for(int j=0;j<3;j++)B.vanish(7*j+i);
      for(auto&r:B.T.A){
         System::Row w{};for(int j=0;j<21;j++)w[j]=r[tags[j]];
         A.add(w);
      }
      A.reduce();
   }
};
struct Set{
   const Restore&K;
   int n;
   Matrix M;
   Row r;
   array<int,21> val{};
   array<int,7> lim{};
   vector<Row> rows;
   Set(const Restore&K,Obj p,int k,int l,const Matrix&M):K(K),n(p.first[2]),M(M){
      auto [s,m,v,a,b]=p.first;
      r.s=s;r.x=p.second;r.u[k]=64*a;r.u[l]=64*b;
      for(int j=0;j<7;j++){
          val[K.at[j]]=r.x[j];val[K.at[j+14]]=r.u[j];
          int t=K.tags[j];
          lim[j]=isqrt((t<14?M[t-7].zz:M[t-14].uu)/s);
          if(j>=2&&j!=k&&j!=l&&j!=6)assert(!M[j].uu&&!M[j].zz);
      }
      for(int i=7;i<21;i++){
          auto&d=K.A.A[i];U h=0;
          for(int j=i;j<21;j++)h+=d[j]*val[j];
          assert(!(h&(K.mod-1)));
      }
      rec(6);
   }
   bool strict(F z){
      auto v=local_row(z);
      return PS::sval(v[0])>=n+2&&PS::sval(v[4])>=n+2;
   }
   void rec(int j){
      if(j==4&&!strict(F{r.u[0],r.u[1]}))return;
      if(j<0){
         if(!strict(r.z))return;
         Matrix V=M;assert(r.ok(V));
         rows.push_back(r);return;
      }
      auto&w=K.A.A[j];U t=0;
      for(int i=j+1;i<21;i++)t-=w[i]*val[i];
      t&=K.mod-1;if(t%w[j])return;
      int step=K.mod/w[j],h=lim[j],v=K.tags[j];
      for(int p=-h+rem2(int(t/w[j])+h,step);p<=h;p+=step){
          val[j]=p;
          if(v<14){
             int b=v-7;r.z[b]=p;auto s=M[b];
             if(!sub(s,r.s,r.x[b],p,r.u[b]))continue;
          }else r.u[v-14]=p;
          rec(j-1);
      }
   }
};
using Sig=pairwhole120::Key;
using Power=pairwhole120::Moment;
// Adjoint tests at two and four. All entries in the hash take
// values modulo 128. Use four times the linear terms, twice the squares.
struct Filter{
   Mat C;
   vector<int> g;
   array<int,8> d{};
   int n;
   Mat w{},lambda[3];
   Filter(int i,int j,Obj p){
      auto [s,m,z,a,b]=p.first;
      bool vac=!s;
      if(vac){g={0,1,2,3,4,5,6,7};}
      else g=pairwhole120::repr(m&255,i);
      n=z/4;assert(z%4==0);
      C=local_row(p.second);
      for(auto&u:C)u=u.divide(n);
      for(int k:g){
         auto v=C[k].inv();w[k]=v*v.bar();
         d[k]=vac?-(1+sign(i^j,k)+16*(k==0)):a*(a+b*sign(i^j,k));
         for(int t=0;t<3;t++)lambda[t][k]=C[k^(1<<t)]*v;
      }
   }
   void append(Power&M,Mat B){
      for(auto&x:B)x=x.divide(n);
      for(int h=0;h<8;h++){
         Z p[5]{};
         for(int k:g)if(d[k]){
            auto v=B[k^h]*B[k].bar()*w[k];auto q=v*U(2*d[k]);
            p[0]=p[0]+q*2u;p[1]=p[1]+q*v;
            for(int l=0;l<3;l++)p[2+l]=p[2+l]+q*lambda[l][k]*2u;
         }
         for(auto&z:p)M.take(z);
      }
   }
   Sig goal(const LowRecord&r,const Signed&a){
      F z{};for(int l=0;l<6;l++)z[l]=2*a.xy[6+l];z[6]=r.p[9]/2048;z[7]=32;
      auto b=local_row(z);
      for(auto&w:b)assert(w.div(2));
      Power M;append(M,b);
      return M.code();
   }
   Sig code(const Row&z){
      Power M;append(M,local_row(z.z));
      auto v=local_row(F{z.u[0],z.u[1]});bool zero=true;
      for(auto&w:v)if(!w.div(8<<n))zero=false;
      if(!zero)append(M,v);
      return M.code();
   }
};
// Keep all row choices with the same hash until the cumulative Gram test.
struct Table{
  struct Value{
      Sig h;
      Row r;
  };
  struct Combi{
      const Row*a=nullptr,*b=nullptr;
      bool apply(Matrix&M)const{return (!a||a->ok(M))&&(!b||b->ok(M));}
  };
  using Whole=map<Sig,vector<Combi>>;
  map<int,Restore> forms;
  map<Obj,vector<Value>> rows;
  map<Xset,Whole> R;
  System B;
  Matrix M;
  int i,j,k,l;
  Sig target;
  Table(const System&B,const Matrix&M,int i,int j,const LowRecord&r,const Signed&a):B(B),M(M),i(i),j(j),k(indexof(i)),l(indexof(j)){
     target=Filter(i,j,{{},column(r,a)}).goal(r,a);
  }
  const vector<Value>& items(const Obj&u){
     auto[it,fresh]=rows.try_emplace(u);auto&D=it->second;
     if(!fresh)return D;
     int m=u.first[1]&255;
     auto&K=forms.try_emplace(m,B,m,k,l).first->second;
     Set S(K,u,k,l,M);Filter F(i,j,u);
     for(auto&z:S.rows)D.push_back({F.code(z),z});
     return D;
  }
  const Whole& make(const Xset&p){
      auto[it,fresh]=R.try_emplace(p);auto&W=it->second;
      if(!fresh)return W;
      if(p.empty()){W[Sig{}].push_back({});return W;}
      auto&u=items(p[0]);
      if(p.size()==1){
         for(auto&t:u)W[t.h].push_back({&t.r});
      }else{
         assert(p.size()==2);auto&v=items(p[1]);
         for(auto&a:u)for(auto&b:v){
             Matrix V=M;
             if(a.r.ok(V)&&b.r.ok(V))W[a.h+b.h].push_back({&a.r,&b.r});
         }
      }
      return W;
  }
  template<class F>bool match(const Xset&p,const Xset&q,F fn){
     auto&A=make(p);if(A.empty())return false;
     auto&B=make(q);
     for(auto&[b,v]:B){
        auto it=A.find(target+(-b));if(it==A.end())continue;
        for(auto&x:v)for(auto&y:it->second){
            Matrix V=M;
            if(x.apply(V)&&y.apply(V)&&fn(x,y))return true;
        }
     }
     return false;
  }
};
struct Needed{
   Engine&E;
   map<Tag,bool> memo;
   explicit Needed(Engine&E):E(E){}
   bool some(Tag t){
       auto[it,fresh]=memo.try_emplace(t);
       if(fresh)for(auto&z:E.load(t)){
           auto p=second120::profile(z.x[0],0,false);assert(p);
           if(leading2(p->first,p->second))return it->second=true;
       }
       return it->second;
   }
   bool hit(const Xset&p,const Xset&q){
       for(auto D:{&p,&q})for(auto&v:*D)if(some(v.first))return true;
       return false;
   }
};
// The (0,e) entry supplies independent tests modulo 64, or 128
// on squares. Compare the two off-induction contributions.
using First=pair<Xset,Xset>;
struct Hit{
   F sq{};
   Obj cross{};
   Sig moment{};
   int bit=0;
};
struct Score{
   int i,j;map<Obj,Sig> cache;
   Score(int i,int j):i(i),j(j){}
   Sig code(Obj d){
      auto[it,fresh]=cache.try_emplace(d);
      if(!fresh)return it->second;
      auto[s,m,n,a,b]=d.first;
      Mat C=local_row(d.second);for(auto&z:C)z=z.divide(n/4);
      Power P;
      for(int g:pairwhole120::repr(m&255,i)){
          P.p=0;
          auto iv=C[g].inv();Mat L{},R{};
          for(int k=0;k<8;k++){
             L[k]=C[g^k]*iv;
             R[k]=iv*U(16*(a*sign(i,g^k)+b*sign(j,g^k))/(1<<(n/4)));
          }
          U w=a*a;
          for(int k=1;k<8;k++)for(int l=0;l<=k;l++)P.take(L[k]*L[l]*U(w*(1+(k!=l))));
          for(int k=0;k<8;k++)for(int l=0;l<=k;l++){
             auto x=R[k]*R[l].bar();
             P.take(x*(2*w));P.take(x*x*w);
             for(int h:{1,2,4})P.take(L[h]*x*(2*w));
          }
      }
      return it->second=P.code();
   }
   Hit make(const First&v){
      auto&[p,q]=v;
      Hit u;u.bit=full120::shape(p,q);
      for(auto D:{&p,&q})for(auto&z:*D){
         auto[s,m,n,a,b]=z.first;
         if(b){assert(a==1&&b==1&&s==4&&!u.cross.first[0]);u.cross=z;}
         else for(int k=0;k<7;k++)u.sq[k]+=s*z.second[k]*z.second[k];
         u.moment=u.moment+code(z);
      }
      return u;
   }
};
bool together(const Matrix&M,const Hit&a,const Hit&b){
    if(!(a.moment==b.moment)||a.cross!=b.cross)return false;
    auto [t,x]=a.cross;int s=t[0];
    for(int k=0;k<7;k++)if(a.sq[k]+b.sq[k]+s*x[k]*x[k]>M[k].xx)return false;
    return true;
}
void run(char**argv){
 pairsieve120::init();auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
 ifstream f(argv[2],ios::binary),g(argv[3],ios::binary);
 ofstream dst(argv[4],ios::binary),fl(argv[5],ios::binary);
 assert(f&&g&&dst&&fl);
 Signed a;Clip c;
 vector<Signed> src;
 vector<int> out;
 int id=0,n=0,last=-1;
 map<int,int> counts;
 map<F,vector<State>>H;
 while(a.read(f)){
    int b=g.get();int k=id++;assert(b>0&&b<=64);src.push_back(a);out.push_back(b);if(b==64)continue;
    auto&r=L.at(a.pos-1);int h=pairmask(r);
    assert(h==3||h==10);
    auto&p=r.p;
    assert(p[12]%16384==0&&p[13]%16384==0);
    if(h==10){
       assert(!a.xy[2]&&!a.xy[8]&&a.xy[4]%16==0&&a.xy[10]%16==0);
       assert(abs(a.xy[4])<=16&&abs(a.xy[10])<=16);
       F q{p[12],p[13],p[8],p[9]};
       assert(q==2048*F({8,16,-14,28})||q==2048*F({8,24,-10,32})||
              q==2048*F({16,0,-14,32})||q==2048*F({16,0,-14,28}));
    }
    int e=c.tighten(r,a,other_label(h));H[F{h,e,a.pos}].push_back({b,a,k});
 }
 assert(id==15974&&f.eof()&&g.get()==-1);
 pairwhole120::Universal A;
 map<F,pairwhole120::Global> bank;
 map<F,Engine> engines;map<F,Needed> codes;
 for(auto&[k,v]:H){
    auto&r=L.at(k[2]-1);int h=pairmask(r);Grid G(h,r,O.at(r.id),c.E[k[1]]);
    if(last!=k[1]){last=k[1];codes.clear();engines.clear();}
    map<pairwhole120::Indices,array<PlanMix,2>> saved;
    for(auto&st:v){
       int b=st.b;auto&a=st.a;auto M=matrix(r,a);
       pairwhole120::Indices key(G,M,a);
       auto it=saved.find(key);
       if(it==saved.end()){
          auto&I=bank.try_emplace(F{k[1],G.i,G.j},G.i,G.j,c.E[k[1]],A).first->second;
          auto&T=bank.try_emplace(F{k[1],G.j,G.i},G.j,G.i,c.E[k[1]],A).first->second;
          pairwhole120::Joint R(G,M,a,I,T);
          array<PlanMix,2> Q{PlanMix(R.I,a.xy[G.k],R.left,M),PlanMix(R.J,a.xy[G.l],R.right,M)};
          it=saved.emplace(key,move(Q)).first;
       }
       auto B=G.system(M);
       int y=0;vector<Hit> left;
       for(int e=0;e<2;e++){
          auto&Q=it->second[e];int i=e?G.j:G.i,j=e?G.i:G.j;
          auto&N=engines.try_emplace(F{k[1],i,j},i,j,bank.at(F{k[1],i,j})).first->second;
          auto&W=codes.try_emplace(F{k[1],i,j},N).first->second;auto&goal=N.list({{},column(r,a)});
          Table T(B,M,i,j,r,a);Score P(i,j);
          for(auto&row:Q.opts){auto&[p,q]=row;
             int m=full120::shape(p,q)<<(3*e);if(!(b&m))continue;
             if(e&&(y&m)&&(y&(b&7))==(b&7))continue;
             if(i==3&&j==7&&a.xy[4]+a.xy[10]&&!W.hit(p,q))continue;
             if(!N.possible(p,q,goal))continue;
             if(e&&left.empty())break;
             auto z=P.make(row);
             if(e&&none_of(left.begin(),left.end(),[&](auto&x){return together(M,x,z);} ))continue;
             bool ok=T.match(p,q,[](const auto&,const auto&){return true;});
             if(ok){
                if(!e)left.push_back(z);
                else for(auto&x:left)if(together(M,x,z))y|=x.bit|m;
                if(y==b)break;
             }
          }
       }
       assert(!(y&~b));out[st.id]=y;
       if(y)counts[h]++;
       ++n;
    }
 }
 cout<<"Matched "<<n<<" "<<counts[3]<<" "<<counts[10]<<endl;
 set<int> P,I;set<Basis>E;int keep=0;
 for(int k=0;k<id;k++)if(out[k]){
    auto&u=src[k];auto&r=L.at(u.pos-1);
    P.insert(u.pos);E.insert(r.E);I.insert(r.id);
    u.write(dst);fl.put(char(out[k]));keep++;
 }
 dst.close();fl.close();assert(dst&&fl);
 cout<<"Left "<<keep<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRJOINT_INCLUDE
int main(int argc,char**argv){
    assert(argc==6);
    liftpair120::run(argv);
}
#endif
