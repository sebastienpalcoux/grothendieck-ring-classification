// Matched parity at the two half masses of conductors eight and sixty.
// C++17 with assertions. Arguments: records from octmultiquarters and output.
#define OCTMULTIQUARTERS_INCLUDE
#include "octmultiquarters.cc"
namespace quarter120 {
using namespace glob;
int val(F a){
  int v=0;while(v<16&&res(a)==0){a=divide(a);++v;}return v;
}
int mixed(Mat c,const Basis&E){
   F cc[8]{};
   for(int g=0;g<8;g++){
      cc[g]=divide(divide(Space::cv(c[g])));assert(res(cc[g])==1);
   }
   int best=0;
   for(auto [z,k]:op(E,255,2).zs){
      F ag[8]{};
      for(int g=0;g<8;g++)ag[g]=times2(actratio(g,2),act(g,z),16);
      int b=16;
      for(int h=0;h<8;h++)for(int g:{3,5,6})
         b=min(b,val(times2(ag[h],cc[g],16)-times2(ag[h^g],cc[0],16)));
      best=max(best,b);
   }
   return best;
}
int measure2(const Orbit&y,const Mat&c){
   int minval=80;
   for(int h=0;h<8;h++)for(int g:{3,5,6})
      minval=min(minval,PS::sval(y.c[h]*c[g]-y.c[h^g]*c[0])-4);
   return minval;
}
using Vec128=array<unsigned char,114>;
Vec128 add128(Vec128 a,const Vec128&b){
   for(int i=0;i<int(a.size());i++)a[i]=(a[i]+b[i])&31;return a;
}
Vec128 minus128(Vec128 a,const Vec128&b){
   for(int i=0;i<int(a.size());i++)a[i]=(a[i]-b[i])&31;return a;
}
struct Gr{
    int mask,n;
    bool operator<(const Gr&x)const{return tie(mask,n)<tie(x.mask,x.n);}
};
struct Point{
   Vec128 v{};
   int label,match;
   bool operator<(const Point&x)const{return tie(label,match,v)<tie(x.label,x.match,x.v);}
};
using Records=vector<Point>;
int required(const Orbit&y){
   static constexpr int modes[]={1,5,2,6,3,7,4};
   int m=0;
   for(int k=0;k<7;k++)if(y.mask>>k&1)m|=1<<modes[k];
   return m;
}
struct Test{
  Basis E;
  map<Gr,Records> points;
  map<vector<Gr>,int> results;
  explicit Test(Basis E):E(E){}
  const Records& get(Gr g){
     auto[it,fresh]=points.try_emplace(g);
     if(!fresh)return it->second;
     auto&o=op(E,g.mask,g.n);
     set<Point> cur;
     bool vacuum=g.mask==255;
     F p[8];for(int k=0;k<8;k++)p[k]=actratio(k,g.n);
     F fac=power(rho,g.n,64);
     for(auto [z,sg]:o.zs){
        int c=colour(z,g.n).code;
        Point r;r.label=sg;r.match=c==163?1:c==165?2:0;
        if(vacuum)assert(r.match);
        auto f=times2(fac,z,64);
        int v2=jet(f,2),v5=jet(f,5);
        F u=power(z,95,16);
        for(int h=1;h<8;h++){
           F y=times2(p[h],times2(act(h,z),u,16),16);
           F a{},b{};
           if(vacuum){a=8*y;b=8*times2(y,y,32);}
           for(int j=0;j<(vacuum?8:o.span);j++){
              int d=o.part[j];
              if(vacuum&&sign(7,d)<0)continue;
              F t=residue(act(d,y),16);
              a=a+(vacuum?-1:1)*t;b=b+(vacuum?-1:1)*times2(t,t,32);
           }
           for(int k=0;k<8;k++){
              r.v[2+(h-1)*16+k]=rem2(2*a[k],32);
              r.v[10+(h-1)*16+k]=rem2(b[k],32);
           }
        }
        for(int k=1;k<16;k+=2){
           int m=vacuum?4:o.span;
           r.v[0]=rem2(m*k*v2,32);r.v[1]=rem2(m*k*v5,32);
           cur.insert(r);
        }
     }
     it->second.assign(cur.begin(),cur.end());
     return it->second;
  }
  // Return a mask of the possible signatures on the size-four group.
  // Bit 0 is index four and bit 1 is index seven.
  int test(vector<Gr> w){
     sort(w.begin(),w.end());
     auto[it,b]=results.try_emplace(w);
     if(!b)return it->second;
     for(auto g:w)if(g.mask==36)
         for(auto& p:get(g))assert(!p.match);
     if(w.size()==4)return 0;
     if(w.size()==1)assert(w[0].n<=6);
     const auto& goal=get({255,2});
     int n=w.size();assert(n>=1&&n<=3);
     const auto& X=get(w[n-1]);if(X.empty())return false;
     static const Records zero={Point{Vec128{},0,0}};
     const auto& Y=n>=2?get(w[n-2]):zero;
     const auto& Z=n==3?get(w[0]):zero;
     if(n==3){
        assert(w[0].mask==36&&w[1].mask==36);
        for(const auto& p:Y)assert(p.label==2||p.label==5);
        for(const auto& p:Z)assert(p.label==2||p.label==5);
     }
     map<Vec128,set<pair<int,int>>> T;
     for(auto&p:Y)for(auto&q:Z){
        if(n==3&&p.label!=q.label&&p.label+q.label==7)continue;
        T[add128(p.v,q.v)].insert({p.match|q.match,p.label*10+q.label});
     }
     for(auto&p:X)for(auto&q:goal){
         auto a=T.find(minus128(q.v,p.v));if(a==T.end())continue;
         for(auto [f,sg]:a->second){
            if(!((f|p.match)&q.match))continue;
            if(n==2&&p.label+sg/10==7&&min(p.label,sg/10)==2)continue;
            assert(n==3&&w[2].n==6);
            if(p.label==4){
               assert(w[2].mask==60&&w[0].n==2&&w[1].n==2&&sg==55);
               it->second|=1;
            }else{
               assert(p.label==7&&w[2].mask==164&&w[0].n<=6&&w[1].n<=6&&sg==22);
               it->second|=2;
            }
         }
     }
     return it->second;
  }
  int assign(map<int,int> m,const Rows&t,vector<Gr> chosen={}){
     if(m.empty())return test(chosen);
     int found=0;
     auto [i,k]=*m.begin();auto&y=t.rows[i];
     int mask=required(y);assert((mask&36)==36);
     for(int z:{36,60,102,164,254}){
        if((mask&z)!=mask)continue;
        int s=z==36?2:z==254?8:4;
        if(y.size>s||k*y.size<s)continue;
        auto b=m;
        if(!(b[i]-=s/y.size))b.erase(i);
        chosen.push_back({z,y.n});
        found|=assign(b,t,chosen);
        chosen.pop_back();
     }
     return found;
  }
  int split(const vector<int>&ids,const Rows&t){
     map<int,int> m;
     for(int i:ids)if(t.rows[i].a)++m[i];
     if(m.size()!=1)return 0;
     const auto&y=t.rows[m.begin()->first];
     int a=required(y),result=0;
     for(int k=1;k<8;k++)if(k!=2){
        int mask=4+(1<<k);if((a&mask)!=a)continue;
        for(auto[z,sg]:op(E,mask,y.n).zs){
           int c=colour(z,y.n).code;
           if((c==163||c==165)&&sg!=2){
               assert(mask==132&&sg==7);result=2;
           }
        }
     }
     return result;
  }
};
struct Trial:Fit{
   Test&f;
   int c[4]={};
   Trial(const Rows&t,Test&f):Fit(t),f(f){lim=1000000;}
   void save(const Node&a)override{
      bool common=true,pair=true,large=true;
      map<int,int> m;
      for(int z:a.ix){
         auto&y=t.rows[z];++m[z];
         if(y.a!=64||y.b!=64)common=false;
         if(y.a+y.b!=128||abs(y.a-y.b)!=128)pair=false;
         if(y.a!=128||y.b!=128)large=false;
      }
      if(large)return;
      assert(pair||common);
      int j=pair?1:0;
      c[j]=1;
      c[2+j]|=pair?f.split(a.ix,t):f.assign(m,t);
   }
};
struct HalfSearch{
    map<Basis,Test> tests;
    map<pair<Basis,Key>,int> cache;
    map<int,G23> C;
    map<pair<int,int>,int> val;
    int first=0,second=0,both=0,common=0,split_count=0,union_count=0,n4=0,n7=0;
    int left=0;
    set<int> positions,orders;
    set<Basis> lat;
    bool check(const Entry&r,const Basis&o,Vac&v){
        if(r.u[46]!=32768||r.u[26]||r.u[48]||r.u[50]||r.u[52])return true;
        assert(r.u[25]==0&&r.u[27]==32768);
        int b=r.u[42]/2048,d=r.u[44]/2048;
        assert(((b==8&&d==8)||(b==12&&d==0)));
        assert((extra120::profile(r.u)==extra120::Profile{
                  32,32-b,b,16-d,d,16,16,32,0,32,0,32,0,-16,32,8,-16}));
        Stable S(r.u,2,v);
        Mat c=S.C;for(auto&z:c)z=z.divide(11);
        int w=measure(c,7);
        if(w==14)return true;
        Key xs;for(int j=0;j<7;j++)xs[j]=r.u[off+X12+j];
        auto[it,add]=cache.try_emplace({r.E,xs},0);
        if(add)it->second=mixed(c,r.E);
        int mi=it->second;
        ++val[{w,mi}];assert(mi==8||mi==10);
        auto i=C.find(r.id);
        if(i==C.end())i=C.emplace(r.id,quarter120::common(o)).first;
        FSpace H(5,S);assert(H.lambda()&&H.gamma());
        Rows t(r.u,S,H,i->second,r.E);assert(t.calls<=t.L);
        vector<Orbit> rows;
        for(auto&y:t.rows){
           if(y.a%64||y.b%64||(y.a+y.b)%128)continue;
           if(y.a==128&&y.b==128)continue;
           if(measure2(y,c)<8)continue;
           rows.push_back(y);
        }
        t.rows.swap(rows);
        auto& g=tests.try_emplace(r.E,r.E).first->second;
        Trial a(t,g);a.run();assert(a.work<=a.lim);
        first+=a.c[0];second+=a.c[1];both+=a.c[0]&&a.c[1];
        split_count+=bool(a.c[3]);common+=bool(a.c[2]);
        union_count+=bool(a.c[2]|a.c[3]);
        if(a.c[2]&1){assert(b==8);++n4;}
        if(a.c[2]&2)++n7;
        return false;
    }
    void replay(istream&input,ostream&out){
        prepare();six120::C.init();
        auto O=basefour::orders(5,2);
        Vac v(32,Basis{},Gram(32,Basis{},{}),3);
        Entry r;
        while(r.read(input))if(check(r,O.at(r.id),v)){
            r.write(out);++left;orders.insert(r.id);
            positions.insert(r.position);lat.insert(r.E);
        }
        assert(input.eof()&&out);
        for(auto [k,m]:val)cout<<"Valuation "<<k.first<<" "<<k.second<<" "<<m<<endl;
        cout<<"Rows "<<first<<" "<<second<<" "<<both<<endl;
        cout<<"Groups "<<common<<" "<<split_count<<" "<<union_count<<" "<<n4<<" "<<n7<<endl;
        cout<<"Left "<<left<<" "<<positions.size()<<" "<<orders.size()<<" "<<lat.size()<<endl;
    }
};
}
#ifndef OCTMULTIHALFPAIR_INCLUDE
int main(int n,char**a){
   assert(n==3);
   ifstream input(a[1]);assert(input);
   ofstream out(a[2]);assert(out);
   quarter120::HalfSearch s;s.replay(input,out);
}
#endif
