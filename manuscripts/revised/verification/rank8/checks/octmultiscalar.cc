// Mixed moments on the proper support. C++17, assertions enabled.
// Arguments: projection catalog, records and flags of octmulticoordtest,
// output file, output flags.
#define OCTMULTICOORDTEST_INCLUDE
#include "octmulticoordtest.cc"
namespace scalar120 {
using namespace adj120;
using adj120::Join;
using coord120::normalized;
using G8=array<F,8>;
using Mix=array<unsigned char,72>;
Mix submix(const Mix&a,const Mix&b){Mix p;for(int i=0;i<72;i++)p[i]=(a[i]-b[i])&63;return p;}
struct Datum{
  F z;
  int code,j2;
  G8 v,r;
  Datum(F x,int n,int b):z(residue(x,16)),code(b),j2(radical(z)[4]*(1<<n/4)){
      auto a=power(z,383,64);assert(times2(a,z,64)==::one);
      F d=residue(times2(act(1,z),a,64)-::one,64);
      for(int g=0;g<8;g++){
         v[g]=residue(act(g,z),64);
         r[g]=residue(act(g,d),64);
      }
  }
};
struct Terms{
    int b,n;
    G8 c;
    Terms(F x,int b,int n):b(b),n(n){
        auto w=local_row(x);
        for(int i=0;i<8;i++){
           auto z=w[i].divide(n/4);
           assert((z-Z{1}).div(2));
           c[i]=residue(four120::Space::cv(z.inv()),64);
        }
    }
    Mix get(const Datum&D){
       Mix u{};
       for(int g=0;g<(n?4:8);g++){
          int w=n?1+b*sign(1,g):-(16*(g==0)+1+sign(1,g));if(!w)continue;
          auto a=times2(c[g],D.v[g],64);
          auto s=times2(a,a,64);
          for(int i=0;i<8;i++){
              u[i]+=(w+32*(!n&&!g))*s[i];
              u[i+8]+=2*w*a[i];
          }
          for(int i=0;i<8;i++)for(int j=1;j<8;j++)u[16+7*i+j-1]+=2*w*D.r[g][i]*a[j];
       }
       for(auto&x:u)x&=63;
       return u;
    }
};
struct Bank{
    Basis W;
    using C=set<array<int,2>>;
    using Items=map<Mix,C>;
    map<tuple<F,int,int>,Items> opt;
    map<int,vector<Datum>> P;
    Bank(const Basis&E):W(doubled(E)){}
    const vector<Datum>& load(int n){
       auto[it,b]=P.try_emplace(n);auto&L=it->second;
       if(!b)return L;
       if(!n){
          induction(W).each([&](F z){
             if(six120::C.good(residue(z,16),0,true)){
                assert(residue(z,2)==::one);
                L.emplace_back(z,0,0);
             }return false;
          });return L;
       }
       auto R=kernel(W,section120::mask(Tag{4,1,0,6,n}));for(int i=0;i<n;i++)cut(R);
       auto t=power(half(prod(prod(rho,rho),prod(rho,rho))),n/4,16);
       Slice(R,n).each([&](F x){
          F z=times2(residue(x,16),t,16);
          if(residue(z,2)!=::one||!six120::C.good(z,0,false))return false;
          auto p=second120::profile(z,0,false);assert(p);
          int m=six120::C.masks[p->first].sig;if(m&1)m^=255;
          int k=0;for(int j=1;j<8;j++){
            int a=0;for(int g=0;g<8;g++)if(sign(j,g)<0)a|=1<<g;
            if(a==m)k=j;
          }
          assert(k);
          int q=k+8*leading2(p->first,p->second)+16*((p->first>>1)&1);
          L.emplace_back(z,n,q);
          return false;
       });
       return L;
    }
    const Items& get(F x,int b,int n){
       auto[it,f]=opt.try_emplace({x,b,n});auto&U=it->second;if(!f)return U;
       Terms t(x,b,n);
       for(auto&v:load(n)){
          auto r=t.get(v);
          for(int m=1;m<(n?16:2);m+=2){
             Mix p{};
             for(int i=0;i<72;i++)p[i]=(r[i]*m*(i<8?m:1))&63;
             U[p].insert({v.code,(m*v.j2)&31});
          }
       }
       return U;
    }
    using Pair=array<int,2>;
    map<Items,int> ids;
    vector<const Items*> V;
    map<tuple<F,int,int>,int> cuts;
    map<array<int,3>,set<Pair>> cache;
    int id(F x,int b,int n){
       auto[it,newkey]=cuts.try_emplace({x,b,n},-1);
       if(newkey){
          auto&v=get(x,b,n);
          auto[t,fresh]=ids.try_emplace(v,int(ids.size()));
          if(fresh)V.push_back(&t->first);
          it->second=t->second;
       }
       return it->second;
    }
    const set<Pair>& solve(int h,int i,int j){
       auto[it,fresh]=cache.try_emplace(array<int,3>{h,i,j});
       if(!fresh)return it->second;
       auto&A=*V.at(i);auto&B=*V.at(j);auto&C=*V.at(h);
       auto&out=it->second;
       for(auto&[q,I]:C)for(auto&[a,H]:A){
          auto it=B.find(submix(q,a));if(it==B.end())continue;
          for(auto [u,j]:H)for(auto [v,k]:it->second){
             if(!((u|v)&8))continue;
             for(auto [_,h]:I)if(!((j+k-2*h)&31))out.insert({u,v});
          }
       }
       return out;
    }
};
void run(const char*catalogue,const char*file,const char*flags,const char*dst,const char*side){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(catalogue);auto O=basefour::orders(5,0);
   map<tuple<int,int,F>,vector<int>> groups;
   Clip C;
   vector<Signed> lifts;
   vector<int> marks,keep;
   ifstream f(file,ios::binary),m(flags,ios::binary);assert(f&&m);
   Signed a;
   while(a.read(f)){
      auto&r=L.at(a.pos-1);auto&p=r.p;
      int l=other(p),m0=m.get();assert(m0>0&&m0<=16);
      if(m0<8){
         assert(l==3);
         int e=C.tighten(r,a,l);
         F x{l,p[10],p[11],p[12]>0,p[13]>0,p[9]==D,
            ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
         groups[{r.id,e,x}].push_back(int(lifts.size()));
      }
      lifts.push_back(a);marks.push_back(m0);keep.push_back(m0<8?0:16);
   }
   assert(f.eof()&&m.get()<0&&lifts.size()==55866);
   map<int,Bank> tables;
   int total=0;
   for(auto&[key,J]:groups){
      auto [id,e,x]=key;int mx=x[1]/2048;
      auto&E=C.E.at(e);auto&r=L.at(lifts[J.front()].pos-1);
      System u;u.parity(O.at(id),E);u.known(r.p);
      int bits=0;for(int j:J)bits|=marks[j];
      Tag t{4,1,0,6,4},s=t,v=t;s[4]=8;v[2]=1;
      vector<Plan>P;
      if(bits&1)P.push_back({s,s});
      if(bits&2)P.push_back({t,t});
      if(bits&4)P.push_back({t,v});
      Selections S(P,u,3,mx);S.run();
      Join H(S,u);
      auto&T=tables.try_emplace(e,E).first->second;
      map<array<int,3>,vector<Selections::Group>> parts;
      for(auto&b:S.chosen0){
          auto&U=*b.A.at(0);auto&V=*b.A.at(1);
          if(!normalized(U)||!normalized(V))continue;
          int bit=V.t[2]?4:U.t[4]==4?2:1;
          int h=T.id(U.x,0,U.t[4]),k=T.id(V.x,V.t[2],V.t[4]);
          parts[{bit,h,k}].push_back(b);
      }
      S.chosen0.clear();
      for(int j:J){
         auto&a=lifts[j];auto&v=L.at(a.pos-1);
         int h=T.id(mirror120::column(v,a),0,0);
         for(auto&[p,B]:parts){
            if(!(p[0]&marks[j]))continue;
            auto&matches=T.solve(h,p[1],p[2]);if(matches.empty())continue;
            S.chosen0.swap(B);
            auto g=H.goal(v,a,3);assert(!g);
            int w=H.check(v,a,g);
            S.chosen0.swap(B);
            if(w!=2)continue;
            for(auto[o,u]:matches){
               int flag=(o==13&&u==13)?1:(o==4&&u==13)||(o==13&&u==4)?2:4;
               if(p[0]!=2)flag|=8;
               keep[j]|=flag;
            }
         }
      }
      ++total;
   }
   cout<<"Scalar "<<C.E.size()<<" "<<total<<endl;
   map<int,int> hist;
   ofstream mask(side,ios::binary),o(dst,ios::binary);assert(mask&&o);
   int n=0;set<int> pos,ids;set<Basis>E;
   for(int j=0;j<int(lifts.size());j++){
      ++hist[keep[j]];
      if(!keep[j])continue;
      ++n;auto&a=lifts[j];a.write(o);mask.put(keep[j]);
      auto&r=L.at(a.pos-1);
      pos.insert(a.pos);ids.insert(r.id);E.insert(r.E);
   }
   mask.close();assert(mask);o.close();assert(o);
   for(auto&[i,x]:hist)cout<<"Tests "<<i<<" "<<x<<endl;
   cout<<"Second "<<n<<" "<<pos.size()<<" "<<ids.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTISCALAR_INCLUDE
int main(int argc,char**argv){
    assert(argc==6);scalar120::run(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
