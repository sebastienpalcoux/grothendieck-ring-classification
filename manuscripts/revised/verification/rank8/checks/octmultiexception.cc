// The remaining conductor-twenty-four alternatives at valuation seven.
// C++17 with assertions. Inputs projection catalog, scalar records,
// scalar mask. Outputs exceptional records and masks in input order.
#define OCTMULTISCALAR_INCLUDE
#include "octmultiscalar.cc"
namespace except120{
using namespace adj120;
using adj120::Join;
using Key=tuple<int,int,F>;
struct Source{
 vector<LowRecord>L;
 vector<Basis> O;
 Clip C;
 vector<Signed> lifts;
 map<Key,vector<int>> groups;
 map<pair<int,Basis>,GlobalLists> bank;
 Source(const char*catalogue,const char*file,const char*flags){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    L=catalog(catalogue);
    O=basefour::orders(5,0);
    ifstream f(file,ios::binary),m(flags,ios::binary);assert(f&&m);
    Signed a;
    while(a.read(f)){
       auto&r=L.at(a.pos-1);auto&p=r.p;
       int l=other(p),b=m.get();assert(b==3||b==16);
       if(b!=16)continue;
       int e=C.tighten(r,a,l);
       F x{l,p[10],p[11],p[12]>0,p[13]>0,p[9]==D,
          ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
       groups[{r.id,e,x}].push_back(int(lifts.size()));
       lifts.push_back(a);
    }
    assert(f.eof()&&m.get()<0&&lifts.size()==2848);
 }
 vector<Plan> plans(const System&u,int l,int mx,const Basis&E){
    LocalLists A(u,l,mx);
    auto&g=bank.try_emplace(make_pair(l,E),E,l).first->second;
    vector<Plan>P;
    for(auto&plan:A.plans){
       int t=0;bool odd=false;
       for(auto&v:plan){
          t+=v[0]*v[2]*v[2];
          if((v[1]+v[2])%2)odd=true;
       }
       if(t==8&&!odd)continue;
       if(g.passes(plan))P.push_back(plan);
    }
    return P;
 }
 template<typename Fn>void each(Fn fn,int first=0,int last=999){
    int i=-1;
    for(auto&[t,I]:groups){
       ++i;if(i<first||i>last)continue;
       auto[id,e,x]=t;int l=x[0],mx=x[1]/2048;
       auto&E=C.E.at(e);auto&r=L.at(lifts.at(I.front()).pos-1);
       System u;u.parity(O.at(id),E);u.known(r.p);
       fn(i,id,e,l,mx,u,E,I);
    }
 }
};
static int sigsign(int mask){
   int m=six120::C.masks[mask].sig;if(m&1)m^=255;
   for(int k=1;k<8;k++){
      int x=0;for(int i=1;i<8;i++)if(sign(k,i)<0)x|=1<<i;
      if(x==m)return k;
   }
   return 0;
}
static int color(F z){
   z=residue(z,2);int a=0;
   for(int i=0;i<8;i++)a+=z[i]<<i;return a;
}
static int localcolor(const F&x,int n){
   auto C=local_row(x);auto y=four120::Pair::shrink(C[0],n);
   for(int i=1;i<8;i++)if(!(four120::Pair::shrink(C[i],n)-y).div(2))return -1;
   return color(four120::Space::cv(y));
}
using Mix=scalar120::Mix;
using section120::Vec;
struct Keys{
    Mix m{};
    Vec v{};
    int j=0;
    bool operator<(const Keys&b)const{return tie(m,v,j)<tie(b.m,b.v,b.j);}
    Keys add(const Keys&a)const{
       Keys k;
       for(int i=0;i<72;i++)k.m[i]=(m[i]+a.m[i])&63;
       k.v=section120::add(v,a.v);k.j=(j+a.j)&127;return k;
    }
    Keys sub(const Keys&a)const{
       Keys k;k.m=scalar120::submix(m,a.m);k.v=section120::add(v,section120::neg(a.v));k.j=(j-a.j)&127;return k;
    }
};
using Terms=set<Keys>;
struct Triple{
    Basis W;
    map<int,vector<pair<F,Vec>>> terms;
    vector<int> reps[9]={{0,1,2,3,4,5,6,7},{},{0,1},{},{0,1,2,3}};
    Triple(const Basis&E):W(doubled(E)){}
    const auto&load(int s){
       auto[it,b]=terms.try_emplace(s);
       auto&md=it->second;if(!b)return md;
       if(!s){
          induction(W).each([&](F z){
             if(six120::C.good(residue(z,16),0,true)){
                assert(residue(z,2)==::one);md.emplace_back(residue(z,16),Vec{});
             }
             return false;
          });
          return md;
       }
       Tag t{s,1,0,s==2?5:6,4};
       auto L=kernel(W,section120::mask(t));
       for(int i=0;i<4;i++)cut(L);
       Slice S(L,4);if(s==2)for(int&x:S.v)x-=4;
       S.each([&](F z){
          auto&v=find_entry(z,4,s==2?32:16);if(!v.good)return false;
          auto a=times2(residue(z,32),half(prod(prod(rho,rho),prod(rho,rho))),32);
          if(color(a)!=4)return false;
          auto p=second120::profile(a,0,false);assert(p);
          int k=sigsign(p->first)+8*leading2(p->first,p->second)+16*((p->first>>1)&1);
          if(s==2)assert(k==21);
          else{if(!(k&8))return false;assert(k==13);}
          md.emplace_back(a,v.values(t,3));return false;
       });
       return md;
    }
    map<pair<int,F>,int>ids;
    map<Terms,int> unique;
    vector<const Terms*> all;
    int id(F x,int s){
       auto[it,b]=ids.try_emplace(make_pair(s,x),-1);if(!b)return it->second;
       auto c=local_row(x);
       F inv[8]{};
       for(int g:reps[s])inv[g]=residue(four120::Space::cv(c[g].divide(s?1:0).inv()),64);
       Terms T;
       for(auto&[z,v]:load(s)){
          auto d=times2(act(1,z),power(z,383,64),64);
          Mix M{};
          for(int g:reps[s]){
             int w=s?1:-(16*(g==0)+1+sign(1,g));
             auto a=times2(inv[g],act(g,z),64);
             assert(residue(a,2)==::one);
             auto r=residue(act(g,d)-::one,64);auto q=times2(a,a,64);
             for(int i=0;i<8;i++){
                M[i]+=(w+32*(!s&&!g))*q[i];
                M[8+i]+=2*w*a[i];
             }
             for(int i=0;i<8;i++)for(int j=1;j<8;j++)M[16+7*i+j-1]+=2*w*r[i]*a[j];
          }
          for(int h=1;h<(s?16:2);h+=2){
             Keys k;
             k.j=((s?s*2:8)*radical(z)[4]*h)&127;
             k.v=v;
             for(int i=0;i<72;i++)k.m[i]=(M[i]*h*(i<8?h:1))&63;
             T.insert(k);
          }
       }
       auto[j,add]=unique.try_emplace(move(T),int(unique.size()));
       if(add)all.push_back(&j->first);
       return it->second=j->second;
    }
    map<pair<int,int>,Terms> pairs;
    const Terms& fetch(int i,int j){
        auto[it,b]=pairs.try_emplace(make_pair(i,j));
        if(b)for(auto&u:*all[i])for(auto&v:*all[j])it->second.insert(u.add(v));
        return it->second;
    }
    map<array<int,4>,bool>valid;
    bool passes(int h,int i,int j,int k){
       auto[it,fresh]=valid.try_emplace(array<int,4>{h,i,j,k},false);
       if(!fresh)return it->second;
       auto&u=fetch(i,j);auto&v=*all[k];
       for(auto&a:*all[h]){
          if(u.size()<v.size()){
             for(auto&b:u)if(v.count(a.sub(b)))return it->second=true;
          }else for(auto&b:v)if(u.count(a.sub(b)))return it->second=true;
       }
       return false;
    }
};
void run(const char*catalogue,const char*file,const char*flags,const char*dest,const char*side){
   Source W(catalogue,file,flags);
   vector<int> keep(W.lifts.size());
   map<int,Triple> B;
   map<int,scalar120::Bank> normal;
   W.each([&](int ix,int id,int e,int l,int mx,const System&u,const Basis&E,const vector<int>&I){
      if(l==7){for(int j:I)keep[j]=4;return;}
      assert(l==3&&id==5094&&mx==0&&u.divisible(64)&&(Check(E).allowed>>3&1));
      auto P=W.plans(u,l,mx,E);
      Selections S(P,u,l,mx);S.run();
      Join J(S,u);
      using Group=Selections::Group;
      vector<Group> other;
      map<array<int,3>,vector<Group>> triples;
      map<array<int,4>,vector<Group>> pairs;
      auto& H=B.try_emplace(e,E).first->second;
      auto& N=normal.try_emplace(e,E).first->second;
      const Tag a{2,1,0,5,4},b{4,1,0,6,4};
      for(auto&v:S.chosen0){
         Plan p;for(auto z:v.A)p.push_back(z->t);
         if(balance120::special(l,p)&&coord120::normalized(*v.A[0])&&coord120::normalized(*v.A[1])){
            for(auto z:v.A)assert(localcolor(z->x,z->t[4])==1);
            auto f=[&](int i){return N.id(v.A[i]->x,p[i][2],p[i][4]);};
            assert(!p[0][2]&&p[1][2]<=1);
            pairs[{p[0][4],p[1][2],f(0),f(1)}].push_back(v);
         }else if(p==Plan{a,a,b}&&all_of(v.A.begin(),v.A.end(),[](auto z){return localcolor(z->x,4)==4;})){
            auto f=[&](int i){return H.id(v.A[i]->x,p[i][0]);};
            triples[{f(0),f(1),f(2)}].push_back(v);
         }else other.push_back(v);
      }
      S.chosen0.clear();
      for(int j:I){
         auto&a=W.lifts[j];auto&r=W.L[a.pos-1];
         auto x=mirror120::column(r,a);
         assert(localcolor(x,0)==1);
         int w=N.id(x,0,0),h=H.id(x,0);
         auto target=J.goal(r,a,l);assert(!target);
         auto allowed=[&](vector<Group>&v){
            S.chosen0.swap(v);int n=J.check(r,a,target);S.chosen0.swap(v);
            return n==2;
         };
         assert(!allowed(other));
         for(auto&[k,V]:pairs){
            auto&m=N.solve(w,k[2],k[3]);if(m.empty()||!allowed(V))continue;
            assert(k[0]==4&&!k[1]);
            for(auto [z,t]:m){
                if(z>t)swap(z,t);
                assert(t==13&&(z==4||z==13));
                keep[j]|=z==4?1:2;
            }
         }
         for(auto&[k,V]:triples){
            if(H.passes(h,k[0],k[1],k[2])&&allowed(V)){keep[j]|=16;break;}
         }
      }
   });
   map<int,int> hist;
   set<int>pos;set<Basis>E;
   ofstream out(dest,ios::binary),mark(side,ios::binary);assert(out&&mark);
   for(int i=0;i<int(W.lifts.size());i++){
      ++hist[keep[i]];if(!keep[i])continue;
      auto&a=W.lifts[i];a.write(out);mark.put(keep[i]);
      if(keep[i]!=4){pos.insert(a.pos);E.insert(W.L[a.pos-1].E);}
   }
   for(auto [k,n]:hist)cout<<"Separate "<<k<<" "<<n<<endl;
   cout<<"Orders "<<normal.size()<<" "<<pos.size()<<" "<<E.size()<<endl;
   out.close();mark.close();assert(out&&mark);
}
}
#ifndef OCTMULTIEXCEPTION_INCLUDE
int main(int argc,char**argv){
  assert(argc==6);except120::run(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
