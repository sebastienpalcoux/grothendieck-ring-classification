// Signed group lists to accompany the exact angular costs in Python.
#define OCTMULTIPAIRSHAPES_INCLUDE
#include "octmultipairshapes.cc"

namespace pairshapes120::pairsigncost120 {
int dt(F u){assert(bit(u)==1);return ((u[1]+u[3])&2)/2;}

// Order the triangular system with u5 just before u2,u7 and the x entries.
void local(Rows&R){
   Tri<21>L{System::m};
   for(auto row:R.P.B.T.A){
      auto t=row;
      int r[21]={7,8,9,10,11,12,13,14,17,18,20,15,16,19,6,5,4,3,2,1,0};
      for(int i=0;i<21;i++)row[i]=t[r[i]];
      L.add(row);
   }
   L.reduce();
   for(auto&a:R.A)if(a.col==1&&a.n&&(!a.tag)&&
         ((a.s==2&&(a.m==20||a.m==144)&&a.n<=8)||a.m==150||a.s==8)){
      if(a.a==1&&a.n!=4)continue;
      if(a.s==8&&(a.a!=1||a.b!=1))continue;
      if(a.s==4&&a.n==12&&(a.a!=2||a.b!=2))continue;
      int h=dt(four120::Space::cv(a.C[0]));
      for(auto&z:a.C)assert(dt(four120::Space::cv(z))==h);
      auto test=[&](int x,int t){
         if(a.s==2||a.n>4){assert(!h);assert(x==0||(a.s==2&&a.n==4&&t&&abs(x)==32));}
         else if(h)assert(abs(x)==16);else assert(!x||(!t&&abs(x)==32));
      };
      test(a.x[2],a.a);test(a.x[5],a.b);
      if(a.s==8){
        int b=isqrt(R.P.G[1].uu/8);
        auto&r=L.A[11]; U w=0;
        for(int i=0;i<7;i++)w+=r[20-i]*a.x[i];
        for(int x=-b;x<=b;x++)if(x)assert((w+r[11]*x+r[12]*32*a.a+r[13]*32*a.b)&(System::m-1));
      }
   }
}

// Record the signature and the extra parity bit on each global group.
using Sig=long long;
struct Seq{
    Sum v;
    Sig w;
    bool operator<(const Seq&s)const{
       if(v<s.v)return true;
       if(s.v<v)return false;
       return w<s.w;
    }
};
struct Spool {
  map<int,vector<Seq>> D;
  map<Ids,vector<Seq>>M;
  Spool(const Book&B,int e,GL&K){
    for(int i:{1,2,5,6,17,18,19,20,21,24,26,29,39}){
       auto&f=B.C.at(i+(e&&i>=39));set<Seq>T;
       assert(name(f)==i);
       for(auto&z:K.get(f.m,f.n)[1]){
           const int tag=dt(z.z);
           for(int g=1;g<8;g++)assert(dt(act(g,z.z))==tag);
           auto q=GMetric(z.z,f.m,f.a,f.b);auto x=radical(z.z);
           auto val=[&](int u,int a){
              return lowbit((abs(u)*f.s*a*(1<<f.n/4)&127)|128);
           };
           Option o{z.s,z.lead,z.code,val(x[4],f.a),val(x[7],f.b),q.P,q.D,q.X};
           T.insert({{o.p,o.d,o.y,Status(f,o)},o.sgn+8*tag});
       }
       D[i].assign(T.begin(),T.end());
    }
  }
  const vector<Seq>& build(const Ids&u){
    auto[it,b]=M.try_emplace(u);auto&A=it->second;if(!b)return A;
    if(u.empty()){A.push_back({Sum{},0});return A;}
    Ids v=u;v.pop_back();
    bool repeat=!v.empty()&&v.back()==u.back();
    set<Seq>T;
    for(auto&p:build(v))for(auto&q:D[u.back()]){
       if(repeat&&p.w%16>q.w)continue;
       T.insert({p.v+q.v,p.w*16+q.w});
    }
    A.assign(T.begin(),T.end());return A;
  }
  set<Sig> run(const Ids&u){
     Ids v,w;
     size_t a=1,b=1;
     vector<int>seq(u.size());iota(seq.begin(),seq.end(),0);
     stable_sort(seq.begin(),seq.end(),[&](int i,int j){return D[u[i]].size()>D[u[j]].size();});
     vector<int>l(u.size());
     for(int i:seq)if(a<=b){l[i]=1;a*=D[u[i]].size();}else b*=D[u[i]].size();
     for(int i=0;i<int(u.size());i++)(l[i]?v:w).push_back(u[i]);
     auto&V=build(v);auto&W=build(w);
     set<Sig>S;
     assert(u.size()<=10);
     for(auto&p:V){
        Sum t{Hash{}-p.v.p,Hash{}-p.v.d,Hash{}-p.v.y,{}};
        auto j=lower_bound(W.begin(),W.end(),Seq{t,0});
        for(;j!=W.end()&&j->v.p==t.p&&j->v.d==t.d&&j->v.y==t.y;++j){
          if(!(p.v.s+j->v.s).good())continue;
          Sig x=p.w,y=j->w,t=0,m=1;int h=0;
          bool ok=true;
          for(int i=int(u.size())-1;i>=0;i--){
             Sig&z=l[i]?x:y;int g=z%16;z/=16;
             if(i+1<int(u.size())&&u[i]==u[i+1]&&g>h){ok=false;break;}
             t+=m*g;h=g;m*=16;
          }
          if(ok)S.insert(t);
        }
     }
     return S;
  }
};

void verify(char**v){
   File f(v);assert(f.c.E.size()==2);
   ifstream in(v[3]);ofstream out(v[4]);assert(in&&out);
   vector<Ids> L;string line;
   while(getline(in,line)){
      istringstream s(line);int x;Ids t;
      while(s>>x)t.push_back(x);
      L.push_back(t);
   }
   assert(L.size()==63);
   for(int e=0;e<2;e++){
      int idx=e?120:0;assert(f.E.at(idx)==e);
      GL K(f.c.E[e]);Rows first(f,idx,K);Book B(first,K);
      Spool P(B,e,K);
      int n=0,m=0;
      for(int j=0;j<int(L.size());j++){
         auto&u=L[j];
         if(count(u.begin(),u.end(),23)||count(u.begin(),u.end(),40))continue;
         auto q=P.run(u);m+=int(q.size());
         out<<e<<" "<<j<<" "<<q.size();
         for(auto z:q)out<<" "<<hex<<z<<dec;
         out<<"\n";
      }
      for(int j=0;j<int(f.A.size());j++)if(f.E[j]==e){
          Rows r(f,j,K);local(r);++n;
          for(int g=0;g<8;g++)for(auto&z:K.get(0,0)[1])
             assert(dt(four120::Space::cv(r.I[g]))==dt(act(g,z.z)));
      }
      cout<<"Class "<<e<<" "<<n<<" "<<m<<endl;
   }
   out.close();assert(out);
}
}
#ifndef OCTMULTIPAIRSIGNCOST_INCLUDE
int main(int n,char**v){assert(n==5);pairshapes120::pairsigncost120::verify(v);}
#endif
