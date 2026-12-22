// Common parity on the two half masses. C++17 with assertions.
// Arguments: prefix, records of octmultisevenrows, destination and flags.
#define OCTMULTITWINS_INCLUDE
#include "octmultitwins.cc"
namespace fourmodes120{
using namespace twins120;
using twins120::Witness;using twins120::Datum;using twins120::Traits;
using twins120::idx;
using twins120::Source;using twins120::Low;using twins120::XList;
vector<int> reps(int q,int mask){
    vector<int> r;
    int U=0;
    for(int g=0;g<8;g++){
       if((U>>g)&1)continue;
       r.push_back(g);
       for(int h=0;h<8;h++){
          bool ok=true;for(int i=1;i<8;i++)if(((mask>>i)&1)&&sign(i^q,h)<0)ok=false;
          if(ok)U|=1<<(g^h);
       }
    }
    return r;
}
struct Group{
    const Datum* r;
    F v{};
    Witness Y;
    int q,k;
    Group(const Datum&t,int q,int k,const Witness&zero):r(&t),Y(zero),q(q),k(k){
        v[0]=t.s*t.t[2]*t.x[2];v[1]=t.s*t.t[k]*t.x[k];
        v[2]=t.s*t.t[2]*t.t[2];v[3]=t.s*t.t[k]*t.t[k];
        for(int i=2,a=4;i<=5;i++)if(i!=2&&i!=k)v[a++]=t.s*t.t[i]*t.t[i];
        auto a=local_row(t.x);
        for(auto&z:a)z=four120::Pair::shrink(z,t.n);
        auto R=reps(label[q],t.mask);assert(R.size()==size_t(t.s));
        for(int g:R){
           int b=(sign(2,g)*t.t[2]+sign(label[k],g)*t.t[k])/4;
           if(!b)continue;
           assert(abs(b)==1);
           for(int l=0;l<4;l++){
              int w=0;for(int i=2;i<6;i++)w+=sign(label[i],g^eps(l))*t.t[i];
              Y.point(l,w*b,a,g);
           }
        }
    }
};
}
namespace fourmodes120{
using namespace twins120;
struct Wide {
   struct Item{F z;int m;};
   vector<Item> U;
   Wide(){
      auto&C=six120::C;set<F>X;
      for(auto&[k,w]:C.H){
          F z;for(int i=0;i<8;i++)z[i]=int(k>>(4*i))&7;X.insert(normal(z,8));
      }
      assert(X.size()==512);
      for(int m=0;m<512;m+=2){
          auto&M=C.masks[m];if(!M.sig||M.sig==255)continue;
          auto t=power(residue(M.inv,8),47,8);
          for(auto&v:X){
             auto z=times2(t,v,8);
             if(tr(z)%8)continue;
             U.push_back({z,m});
          }
      }
   }
};
struct Reg {
   Banks K;
   Basis E;
   const Wide&W;
   struct Key{
      int c,m;
      F z;
   };
   map<int,vector<Key>>M;
   map<pair<int,int>,set<pair<int,int>>> colors;
   Reg(const Basis&E,const Wide&W):K(E),E(E),W(W){}
   const vector<Key>& vals(int n){
       auto[it,fresh]=M.try_emplace(n);
       auto&L=it->second;
       if(!fresh)return L;
       assert(n==0||n==4||n==8||n==12);
       if(n==0){for(auto&v:K.get(254,0))assert(!v.leading);return L;}
       if(n==4){
          for(auto&r:K.get(254,n))if(r.leading){
             auto T=residue(half(power(rho,4,32)),16);
             auto z=times2(T,r.z,16);L.push_back({color(z),r.type,z});
          }
          K.M.erase({254,n});
       }else{
          int q=32>>(n/4);
          for(auto&v:W.U){
             bool ok=true;
             for(auto&w:E)if(pairing(v.z,w)%q){ok=false;break;}
             if(ok)L.push_back({color(v.z),v.m,v.z});
          }
       }
       return L;
   }
   bool regular(const Group&g){
      auto&r=*g.r;
      int k=label[g.k],n=r.n;
      auto[it,fresh]=colors.try_emplace(make_pair(n,k));
      auto&P=it->second;
      if(fresh){
         set<pair<int,int>>J;
         for(auto&b:K.get(0,0))for(int j=1;j<16;j+=2){
           J.emplace(j*b.j[4]&15,j*b.j[idx[k]]&15);
         }
         for(auto&v:vals(n)){
            int l=sig(v.m,n);if(l==2||l==k)continue;
            auto j=radical(v.z);
            int c1=j[4]*(1<<(n/4))&15,c2=j[idx[k]]*(1<<(n/4))&15;
            for(int s:{-1,1})if(J.count({c1,s*c2&15}))P.emplace(v.c,s);
         }
      }
      int c=color(four120::Space::cv(four120::Pair::shrink(local_row(r.x)[0],n)));
      return P.count({c,signum(r.t[g.k])});
   }
};
}

namespace fourmodes120{
using namespace twins120;
using Trio=array<int,3>;
struct Small{
   struct Set{
      set<Trio> S;
      int n=0;
   };
   map<F,Set> sets;
   map<F,bool> checks;
   Reg& D;int l;
   Small(Reg&D,int l):D(D),l(l){}
   Set& get(const Group&g){
      auto&r=*g.r;
      int n=r.n,c=color(four120::Space::cv(four120::Pair::shrink(local_row(r.x)[0],n)));
      F key{r.s,r.mask,n,c,r.t[g.k]};
      auto[it,fresh]=sets.try_emplace(key);auto&V=it->second;
      if(!fresh)return V;
      for(auto&z:D.K.get(r.mask,n))if(z.c==c){
         V.n=n;
         int a=z.j[4]*r.s/2,b=z.j[idx[l]]*r.s/2*signum(r.t[g.k]);
         for(int u=1;u<64;u+=2)V.S.insert(Trio{a*u&63,b*u&63,z.leading});
      }
      return V;
   }
   bool yes(const vector<const Group*>&v){
      if(v[0]->r->s==8)return true;
      for(auto&g:v)if(g->r->s==1)return true;
      int m=63;F key{};int k=0;
      vector<Set*> S;
      for(auto&g:v){
         auto&s=get(*g);if(s.S.empty())return false;
         m=min(m,((8*g->r->s)<<(s.n/4))-1);
         S.push_back(&s);
         auto&r=*g->r;
         int c=color(four120::Space::cv(four120::Pair::shrink(local_row(r.x)[0],r.n)));
         key[k++]=(r.s*256+r.mask)*65536+256*(r.n*2+(r.t[g->k]<0))+c;
      }
      auto[it,fresh]=checks.try_emplace(key,false);if(!fresh)return it->second;
      set<Trio>T{{0,0,0}};
      for(auto&r:S){
         set<Trio>Y;
         for(auto&x:T)for(auto&z:r->S)Y.insert({(x[0]+z[0])&m,(x[1]+z[1])&m,x[2]|z[2]});
         T.swap(Y);
      }
      for(auto&z:D.K.get(0,0))if(T.count(Trio{4*z.j[4]&m,4*z.j[idx[l]]&m,1}))it->second=true;
      return it->second;
   }
};
}

namespace fourmodes120{
using namespace twins120;
struct Search{
   Small&M; int k;
   const Traits&t;
   struct Recorder {
      virtual void accept(const vector<const Group*>&) = 0;
      virtual ~Recorder() = default;
   };
   Recorder* output;
   int result=0;
   Witness Z;
   vector<Group>L;
   vector<Datum>R;
   vector<const Group*>live;
   long long trials=0,passed=0;
   Search(const Traits&t,const Low&u,int k,Reg&D,Small&M,Recorder* out=nullptr)
        :M(M),k(k),t(t),output(out),Z(t,2^label[k]){
      XList X(t,2);
      for(int h=0;h<8;h++)if(sign(2^label[k],h)>0){
         int m=0;for(int j=1;j<8;j++)if(sign(2^j,h)>0)m|=1<<j;
         X.begin(u,m,h?4:8);
      }
      X.begin(u,4|(1<<label[k]),2);
      for(auto&r:X.rows)if(r.t[2]==2&&abs(r.t[k])==2){

         R.push_back(r);
      }
      X.rows.clear();X.begin(u,4,1);
      for(auto&r:X.rows)if(r.t[2]==4)R.push_back(r);
      XList Y(t,k);Y.begin(u,1<<label[k],1);
      for(auto&r:Y.rows)if(r.t[k]==4)R.push_back(r);
      Witness zero=Z;
      for(auto&row:zero.f)for(auto&h:row)for(int&v:h)v=0;
      for(auto&row:zero.g)for(auto&h:row)for(int&v:h)v=0;
      for(auto&r:R){
         L.emplace_back(r,r.t[2]?2:k,k,zero);
         if(r.s==8&&!D.regular(L.back()))L.pop_back();
      }
      F v{t.xt[2],t.xt[k],32,32,24,24,0,0};
      rec(0,v);
   }
   bool good(){
      for(int l=0;l<4;l++)for(int i=0;i<7;i++)for(int j=0;j<4;j++){
         int a=Z.f[l][i][j],b=Z.g[l][i][j];
         for(auto*r:live){a+=r->Y.f[l][i][j];b+=r->Y.g[l][i][j];}
         if(a%32||b%64)return false;
      }
      return true;
   }
   void rec(int start,F v){
      if(!v[2]&&!v[3]){
         if(v[0]||v[1]||!live[0]->r->t[2]||!live[0]->r->t[k])return;
         trials++;
         if(!good()||!M.yes(live))return;
         passed++;
         int id=live.front()->r->mask;
         for(auto&r:live){
            auto&y=*r->r;
            assert(y.mask==id);
            assert(y.t[2]==2&&abs(y.t[k])==2);
            if(y.s==2)assert((id==12||id==68)&&y.n==10);
            else if(y.s==4&&id==204)assert(y.n==10);
            else if(y.s==4)assert((id==60||id==102)&&!(y.n%4));
            else assert(y.s==8&&id==254&&y.n>0);
         }
         result|=id==254?1:id==204?2:id==60||id==102?4:8;
         if(output)output->accept(live);
         return;
      }
      for(int i=start;i<int(L.size());i++){
         auto&m=L[i];auto w=v-m.v;
         if(w[2]<0||w[3]<0||w[4]<0||w[5]<0)continue;
         if(live.empty()&&m.r->s==1)continue;
         if(m.r->s==1&&v[2]+v[3]>32)continue;
         if(start==i&&m.r->s==1)continue;
         live.push_back(&m);rec(i,w);live.pop_back();
      }
   }
};
}
namespace fourmodes120 {
using namespace twins120;
void run(const char* prefix,const char*file,const char*dst,const char*flags){
  Source A(prefix,file);
  Wide W;map<int,Reg>B;map<pair<int,int>,Small>Q;
  ofstream output(dst,ios::binary),stream(flags,ios::binary);
  int seen=0,retained=0;
  long long trials=0;
  array<array<int,7>,8>counts{};
  set<int>projections,orders;
  set<Basis>lattices;
  for(int j=0;j<int(A.A.size());j++){
    auto&a=A.A[j];auto&r=A.L.at(a.pos-1);F b=mass(r);
    int mask=0,l=0;
    if(b[2]!=16)mask=32;
    else{
       int k=-1;for(int i=3;i<=5;i++)if(b[i]==16){assert(k<0);k=i;}
       assert(k>2);l=label[k];
       for(int w=3;w<=4;w++){
          int e=A.index(j,w);if(e<0)break;
          auto u=A.system(e,j);
          Traits t(r,a,w);int d=exact(u,60);t.tighten(u);
          if(exact(u,4|(1<<k))<7){assert(w==3);mask|=16;}
          System::Row f{};f[16]=f[14+k]=u.m/128;u.T.add(f);
          auto&M=B.try_emplace(e,A.R.E[e],W).first->second;
          auto&T=Q.try_emplace(make_pair(e,k),M,label[k]).first->second;
          Search S(t,u,k,M,T);
          ++seen;trials+=S.trials;
          if(S.result)assert(w==3&&(l==3||l==6));
          mask|=S.result;
          if(d>=9-w)break;
          assert(w<4);
       }
    }
    if(!mask)continue;
    ++retained;
    projections.insert(a.pos);orders.insert(r.id);lattices.insert(r.E);
    a.write(output);stream.put(char(mask));
    for(int i=0;i<6;i++)if((mask>>i)&1)counts[l][i]++;
    ++counts[l][6];
  }
  output.close();stream.close();assert(output&&stream);
  cout<<"Parity trials "<<seen<<" "<<trials<<endl;
  for(int i:{0,3,6,7}){
      cout<<"Binary "<<i;for(auto n:counts[i])cout<<" "<<n;cout<<endl;
  }
  cout<<"Four modes "<<retained<<" "<<projections.size()<<" "<<orders.size()<<" "<<lattices.size()<<endl;
}
}
#ifndef OCTMULTIFOURMODES_INCLUDE
int main(int argc,char**argv){
   assert(argc==5);fourmodes120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
