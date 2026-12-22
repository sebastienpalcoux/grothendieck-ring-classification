// Integral first columns with companion seven, valuation seven.
// C++17, assertions enabled. Inputs catalog, exceptional records and
// flags, half-column flags. Output residual stream in input order.
#define OCTMULTIHALFSIGNS_INCLUDE
#include "octmultihalfsigns.cc"
namespace integralpair120 {
using namespace adj120;
using adj120::Join;
static bool coord(const Selections::Group&b,int l=7){
   array<int,406> v{};
   for(auto z:b.A){
      auto [s,a,t,h,n]=z->t;assert(a==1);
      auto C=local_row(z->x);
      for(auto&c:C)c=four120::Pair::shrink(c,n);
      for(int g:section120::reps(z->t)){
         auto q=C[g].inv();
         int w=1+t*sign(l^2,g);
         array<int,28>p{};int k=0;
         for(int i=1;i<8;i++){
            auto d=C[g^i]*q-Z{U(sign(i,4))};
            for(auto x:{d.a,d.b,d.c,d.d})p[k++]=x&31;
         }
         k=0;
         for(int i=0;i<28;i++)for(int j=0;j<=i;j++)v[k++]+=w*p[i]*p[j];
      }
   }
   for(auto x:v)if(x%32)return false;return true;
}
// On each surviving group z means alpha / 2^(n/4).
using Vect=section120::Vec;
using Profile=vector<pair<Tag,F>>;
F color(const F&x,int n){
   assert(n==8||n==12);
   auto C=local_row(x);
   return residue(four120::Space::cv(C[0].divide(n/4)),2);
}
int step(int a){return (a&127)?lowbit(a&127):128;}
struct Radial{
    using Values=map<Vect,set<pair<bool,int>>>;
    map<Profile,Values> bank;
    Basis W;
    set<int> target;
    Radial(const Basis&E):W(doubled(E)){
       induction(W).each([&](F z){
          if(six120::C.good(residue(z,16),0,true)){
             assert(residue(z,2)==::one);
             target.insert(step(8*radical(residue(z,16))[4]));
          }
          return false;
       });
       assert(!target.empty());
    }
    void single(Values&out,Tag t,F c){
       auto [s,a,b,h,n]=t;
       assert((s==2||s==4)&&a==1&&(n==8||n==12));
       int q=s==2?32:16;
       auto L=kernel(W,section120::mask(t));
       for(int j=0;j<n;j++)cut(L);
       Slice S(L,n);
       if(q==32)for(int&v:S.v)v-=4;
       auto fac=power(half(prod(prod(rho,rho),prod(rho,rho))),n/4,q);
       S.each([&](F x){
          F z=times2(fac,residue(x,q),q);
          if(residue(z,2)!=c)return false;
          auto&v=find_entry(z,0,q);if(!v.good)return false;
          int j=s*(1<<(n/4))*radical(z)[4];
          out[v.values(t,7)].insert({v.leading,step(j)});
          return false;
       });
    }
    const Values&list(const Profile&p){
       auto[it,fresh]=bank.try_emplace(p);
       auto&out=it->second;
       if(fresh){
           if(p.size()==1)single(out,p[0].first,p[0].second);
           else{
              assert(p.size()==2);
              auto&A=list({p[0]});auto&B=list({p[1]});
              for(auto&[r,X]:A)for(auto&[s,Y]:B)for(auto [a,i]:X)for(auto [b,j]:Y){
                 auto&v=out[section120::add(r,s)];
                 if(i==j)for(int u=min(128,2*i);u<=128;u*=2)v.insert({a||b,u});
                 else v.insert({a||b,min(i,j)});
              }
           }
       }
       return out;
    }
    bool test(const Profile&p){
       int k=p[0].first[0]==2?2:1;
       auto&A=list(Profile(p.begin(),p.begin()+k));
       auto&B=list(Profile(p.begin()+k,p.end()));
       for(auto&[v,S]:A){
          auto it=B.find(section120::neg(v));if(it==B.end())continue;
          for(auto [a,i]:S)for(auto [b,j]:it->second)if(a||b)for(int t:target){
              int m=min({i,j,t});
              if(m==128||(i==m)+(j==m)+(t==m)==2)return true;
          }
       }
       return false;
    }
};

// The same mixed columns as in octmultiscalar, with H = ker chi_5.
struct Mixed:scalar120::Bank{
   using Bank::Bank;
   int which(const F&x,int n){
       auto[it,b]=cuts.try_emplace({x,0,n},-1);if(!b)return it->second;
       Items H;
       scalar120::Terms t(x,0,n);
       for(auto&v:load(n)){
          scalar120::Mix r{};
          for(int g=0;g<(n?4:8);g++){
             int w=n?1:-(16*(g==0)+1+sign(5,g));
             auto a=times2(t.c[g],v.v[g],64);
             auto s=times2(a,a,64);
             for(int i=0;i<8;i++){
                 r[i]+=(w+32*(!n&&!g))*s[i];
                 r[i+8]+=2*w*a[i];
             }
             for(int i=0;i<8;i++)for(int j=1;j<8;j++)r[16+7*i+j-1]+=2*w*v.r[g][i]*a[j];
          }
          for(int m=1;m<(n?16:2);m+=2){
             scalar120::Mix p{};
             for(int i=0;i<72;i++)p[i]=(r[i]*m*(i<8?m:1))&63;
             H[p].insert({v.code,(m*v.j2)&31});
          }
       }
       auto[j,add]=ids.try_emplace(move(H),int(ids.size()));
       if(add)V.push_back(&j->first);
       return it->second=j->second;
   }
};
vector<Plan> plans(const System&u,const Basis&E){
   LocalLists A(u,7,0);GlobalLists B(E,7);
   vector<Plan>P;
   for(auto&p:A.plans){
      int m=0;bool odd=false;
      for(auto [s,a,b,h,n]:p){m+=s*b*b;odd|=(a+b)%2;}
      if(m==8&&!odd)continue;
      if(B.passes(p)){
          for(auto [s,a,b,h,n]:p)assert((s==2||s==4)&&a==1);
          P.push_back(p);
      }
   }
   return P;
}
void run(const char*catalogue,const char*file,const char*flags,const char*residueflags,const char*dest){
   halfsign120::Lists W(catalogue,file,flags);
   ifstream side(residueflags,ios::binary);assert(side);
   map<tuple<int,int,int>,vector<int>> groups;
   vector<int>keep;
   for(int j=0;j<int(W.lifts.size());j++){
       auto&a=W.lifts[j];auto&r=W.L[a.pos-1];
       auto&p=r.p;
       assert(!p[10]&&!p[11]&&p[9]>=D*7/8);
       assert(ll(D)*((D+p[9])/2+p[8])!=2LL*p[8]*p[8]);
       groups[{r.id,W.idx[j],p[9]==D}].push_back(j);
       int b=side.get();assert(b==1||b==3);keep.push_back(b==3);
   }
   assert(side.get()<0);
   map<int,Radial>bank;
   map<int,Mixed>mix;
   vector<int>pass(keep.size());
   int profiles=0;
   for(auto&[key,I]:groups){
      auto[id,e,v]=key;auto&E=W.C.E.at(e);
      auto&r=W.L.at(W.lifts[I.front()].pos-1);
      System u;u.parity(W.O.at(id),E);u.known(r.p);
      auto P=plans(u,E);
      Selections S(P,u,7,0);S.run();
      auto&H=bank.try_emplace(e,E).first->second;
      auto&T=mix.try_emplace(e,E).first->second;
      map<Plan,vector<Selections::Group>> B;
      Join J(S,u);
      for(auto&b:S.chosen0)if(coord(b)){
         Plan p;
         for(auto z:b.A)p.push_back(z->t);
         B[p].push_back(b);
      }
      S.chosen0.clear();
      map<array<int,2>,vector<Selections::Group>> selected;
      for(auto&[p,V]:B){
         // Do not assume the valuation patterns before the row tests.
         bool valid=true;
         for(auto t:p)if(t[4]!=8&&t[4]!=12)valid=false;
         if(!valid){
             S.chosen0.swap(V);
             for(int j:I){
                 auto&a=W.lifts[j];auto&r=W.L[a.pos-1];
                 assert(J.check(r,a,J.goal(r,a,7))!=2);
             }
             S.chosen0.swap(V);continue;
         }
         map<Profile,vector<Selections::Group>> blocks;
         for(auto&b:V){
             Profile q;
             for(auto z:b.A)q.emplace_back(z->t,color(z->x,z->t[4]));
             blocks[q].push_back(b);
         }
         for(auto&[q,D]:blocks){
            if(!H.test(q))continue;
            ++profiles;
            Tag a{4,1,0,6,8},b{4,1,0,6,12};
            bool last=q==Profile{{a,::one},{b,::one}};
            if(!last){
               S.chosen0.swap(D);
               for(int j:I){
                  auto&t=W.lifts[j];auto&r=W.L[t.pos-1];
                  assert(J.check(r,t,J.goal(r,t,7))!=2);
               }
               S.chosen0.swap(D);
            }else for(auto&d:D){
                int k=T.which(d.A.at(0)->x,8),l=T.which(d.A.at(1)->x,12);
                selected[{k,l}].push_back(d);
            }
         }
      }
      for(int j:I){
         auto&a=W.lifts[j];auto&z=W.L[a.pos-1];
         int h=T.which(mirror120::column(z,a),0);
         auto goal=J.goal(z,a,7);
         for(auto&[k,V]:selected){
            S.chosen0.swap(V);int t=J.check(z,a,goal);S.chosen0.swap(V);
            if(t!=2)continue;
            pass[j]=1;assert(T.solve(h,k[0],k[1]).empty());
         }
      }
   }
   ofstream o(dest,ios::binary);assert(o);
   for(int i=0;i<int(keep.size());i++)if(keep[i])W.lifts[i].write(o);
   o.close();assert(o);
   cout<<"Lists "<<groups.size()<<" "<<bank.size()<<" "<<profiles<<endl;
   cout<<"Integral "<<count(pass.begin(),pass.end(),1)<<" "<<count(keep.begin(),keep.end(),1)<<endl;
}
}
#ifndef OCTMULTIINTEGRALPAIR_INCLUDE
int main(int n,char**v){
  assert(n==6);integralpair120::run(v[1],v[2],v[3],v[4],v[5]);
}
#endif
