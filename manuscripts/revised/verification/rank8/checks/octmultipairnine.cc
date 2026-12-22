// The two groups of four on the conductor-eight column.
// C++17 with assertions. Input: projection catalog, signed records and
// flags of octmultipairwhole. Output: filtered records and flags.
#define OCTMULTIPAIRWHOLE_INCLUDE
#include "octmultipairwhole.cc"
namespace nine120{
using namespace pairwhole120;
using Grid=saturate120::Grid;
using Project=pairwhole120::Project;
using Matrix=saturate120::Matrix;
using Key=pairwhole120::Key;
struct On {
   F x;int m,b;Key h;
};
struct Rows{
 vector<On> A;
 vector<pair<int,int>> pairs;
 Rows(const Grid&G,const Matrix&M){
   assert(G.i==2&&G.j==7);
   Project P(G,M);
   Quick Q(G.i,G.j);
   auto fn=[&](F x,Mat C,int n,int m,int s,int a,int b){
      if(a==1&&!b&&n==8)Q.add(x,C,n,m,s,a,b);
      return false;
   };
   for(int m:{60,84}){
      Project::Search S(P,4,m);S.each(fn);
   }
   for(auto&z:Q.R)A.push_back({z.x,z.t[1]&255,z.t[1]>>8,z.h});
   for(int k=0;k<A.size();k++)for(int l=0;l<=k;l++){
      auto&x=A[k];auto&y=A[l];
      if(!(x.h==-y.h)||x.x[2]+y.x[2])continue;
      bool ok=true;
      for(int m=0;m<7;m++)if(4*(x.x[m]*x.x[m]+y.x[m]*y.x[m])>M[m].xx)ok=false;
      if(ok)pairs.push_back({k,l});
   }
 }
};
using Full = array<F,8>;
using Mix=array<uint8_t,8+8+64*2>;
Mix submix(const Mix&a,const Mix&b){
   Mix m{};for(int i=0;i<m.size();i++)m[i]=(a[i]-b[i])&63;return m;
}
struct Datum{
   F z;
   bool lead;
   Full v,r;
   Datum(F y,bool lead):z(residue(y,16)),lead(lead){
       F inv=power(z,383,64);
       auto d=times2(inv,act(1,z),64)-::one;
       for(int g=0;g<8;g++){
           v[g]=residue(act(g,z),64);
           r[g]=residue(act(g,d),64);
       }
   }
};
struct Terms{
   int m;
   Full c;
   vector<int> elements;
   Terms(const F&x,int m):m(m){
      auto C=local_row(x);
      if(m==60)elements={0,1,2,3};
      else if(m==84)elements={0,2,4,6};
      else elements={0,1,2,3,4,5,6,7};
      for(int i=0;i<8;i++)
         c[i]=residue(four120::Space::cv(C[i].divide(m?2:0).inv()),64);
   }
   Mix get(const Datum&d,int odd)const{
       Mix v{};
       for(int g:elements){
          int w=m?1:-(16*(g==0)+1+sign(g,5));if(!w)continue;
          F f=times2(c[g],residue(odd*d.v[g],64),64);
          assert(bit(f)==1);
          F s=times2(f,f,64);int h=0;
          for(int i=0;i<8;i++)v[h++]+=2*w*f[i];
          for(int i=0;i<8;i++)v[h++]+=(w+32*(!m&&!g))*s[i];
          f=f-::one;
          for(int i=0;i<8;i++)for(int j=0;j<8;j++)v[h++]+=2*w*d.r[g][i]*f[j];
          for(int i=0;i<8;i++)for(int j=0;j<8;j++)v[h++]+=2*w*f[i]*f[j];
       }
       for(auto&b:v)b&=63;return v;
   }
};
using Items=map<Mix,bool>;
struct Bank{
    Basis W;
    map<pair<int,int>,vector<Datum>> V;
    map<pair<int,F>,int> ids;
    map<Items,int> keys;
    vector<const Items*> values;
    map<F,bool> done;
    Bank(const Basis&E):W(doubled(E)){}
    const vector<Datum>& load(int m,int b){
        auto[it,fresh]=V.try_emplace(make_pair(m,b));
        auto&D=it->second;if(!fresh)return D;
        auto add=[&](F z){
           z=residue(z,16);
           if(!six120::C.good(z,0,!m))return false;
           if(!m){
               assert(bit(z)==1);D.emplace_back(z,false);return false;
           }
           if(bit(z)!=b||!invariant(z))return false;
           auto p=second120::profile(z,0,false);assert(p);
           D.emplace_back(z,leading2(p->first,p->second));return false;
        };
        if(!m)induction(W).each(add);
        else {
           auto L=kernel(W,m);
           for(int j=0;j<8;j++)cut(L);
           F t=power(residue(half(power(rho,4,32)),16),2,16);
           Slice(L,8).each([&](F z){return add(times2(residue(z,16),t,16));});
        }
        return D;
    }
    int tag(int m,const F&x,int b=1){
        auto[it,fresh]=ids.try_emplace(make_pair(m,x));if(!fresh)return it->second;
        Terms T(x,m);
        Items R;
        for(auto&d:load(m,b))for(int k=1;k<=(m?15:1);k+=2){
           auto p=T.get(d,k);
           R[p]|=d.lead;
        }
        auto[j,q]=keys.try_emplace(R,int(values.size()));
        if(q)values.push_back(&j->first);
        return it->second=j->second;
    }
    bool solve(int h,int i,int j){
       auto[it,fresh]=done.try_emplace(F{h,i,j});auto&c=it->second;
       if(!fresh)return c;
       auto&A=*values[h];auto&B=*values[i];auto&C=*values[j];
       for(auto&[x,a]:A)for(auto&[y,b]:B){
           auto p=C.find(submix(x,y));
           if(p!=C.end()&&(b||p->second))return c=true;
       }
       return false;
    }
};
void run(char**argv){
    pairsieve120::init();auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream f(argv[2],ios::binary),g(argv[3],ios::binary);
    ofstream dst(argv[4],ios::binary),fl(argv[5],ios::binary);
    assert(f&&g&&dst&&fl);
    Signed a;Clip c;
    map<pair<int,int>,Grid> grids;
    map<int,Bank> banks;
    set<F> rows;
    int n=0,tried=0,keep=0;
    set<int> P,I;set<Basis> E;
    while(a.read(f)){
        int b=g.get();assert(b>0&&b<=64);n++;
        auto&r=L.at(a.pos-1);int h=pairmask(r);
        if(h==9&&b!=64){
            tried++;
            assert((b&7)==2&&!a.xy[2]&&!a.xy[8]);
            int e=c.tighten(r,a,other_label(h));
            auto&G=grids.try_emplace(make_pair(a.pos,e),9,r,O.at(r.id),c.E[e]).first->second;
            auto&B=banks.try_emplace(e,c.E[e]).first->second;
            Rows R(G,matrix(r,a));assert(!R.pairs.empty());
            int t=B.tag(0,column(r,a));bool ok=false;
            for(auto [p,q]:R.pairs){
                auto&x=R.A[p];auto&y=R.A[q];
                rows.insert(x.x);rows.insert(y.x);
                int i=B.tag(x.m,x.x,x.b),j=B.tag(y.m,y.x,y.b);
                if(B.solve(t,i,j))ok=true;
            }
            if(!ok)continue;
        }
        P.insert(a.pos);E.insert(r.E);I.insert(r.id);
        a.write(dst);fl.put(char(b));keep++;
    }
    assert(n==72352&&f.eof()&&g.get()==-1);
    dst.close();fl.close();assert(dst&&fl);
    cout<<"Mixed "<<tried<<" "<<grids.size()<<" "<<banks.size()<<" "<<rows.size()<<endl;
    cout<<"Left "<<keep<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
#ifndef OCTMULTIPAIRNINE_INCLUDE
int main(int argc,char**argv){
    assert(argc==6);
    nine120::run(argv);
}
#endif
