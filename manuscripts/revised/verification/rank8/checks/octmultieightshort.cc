// The two short groups at the conductor-eight pairs, q=32,j=2.
// C++17 with assertions. Supply the file from octmultisparse, j=2.
#define OCTMULTIEIGHTUNIT_INCLUDE
#include "octmultieightunit.cc"

namespace short120 {
using Tag=array<int,5>; // mask, signature, missing 3, missing 5, equal data
struct Grouped{
   set<Tag> tags;
   using Short=tuple<int,int,int,Coordinates,Sums>;
   Grouped(int pair,Basis E,const Spectral&cuts){
      int j=pair%10;
      for(auto&x:E)x=2*x;
      auto e=[](const Point*p){return five(residue(divide(divide(p->val)),16));};
      map<std::pair<Sums,int>,set<std::pair<int,int>>> target;
      for(auto x:units(E,255)){
         auto y=coord(x->val,2,j);
         target[{sums(*x,2,j,255),project({2*y[0],2*y[1]})}].insert({x->code,e(x)});
      }
      for(int m:pair==23?vector<int>{60}:pair==26?vector<int>{84,102}:vector<int>{150,164}){
         set<Short> A;
         for(auto p:units(E,m))
             A.emplace(p->sg,p->code,e(p),coord(p->val,2,j),sums(*p,2,j,m));
         for(auto&x:A)for(auto&y:A)if(y>=x){
            auto&[k,a,u,c,r]=x;auto&[l,b,v,d,s]=y;
            if(k!=l&&(k==2||k==j||l==2||l==j))continue;
            auto t=combine(r,s);
            set<int> J;
            for(int w=1;w<16;w+=2)J.insert(project({c[0]+w*d[0],c[1]+w*d[1]}));
            for(int h:J){
               auto it=target.find({t,h});if(it==target.end())continue;
               for(auto[g,f]:it->second){
                  assert(k==l);
                  if(!cuts.removes({4,k,separator(g),a!=g&&b!=g}))
                     tags.insert({m,k,a!=g&&b!=g,u!=f&&v!=f,x==y});
               }
            }
         }
      }
   }
};
// A repeated orbit at (2,6), of mask 102. Binary 3 fixes the
// representative fiber. In H, binary 1 exchanges the two fibers.
bool repeated26(Basis E,const Spectral&spec){
   for(auto&v:E)v=2*v;
   map<pair<int,Sums>,vector<const Point*>> C;
   for(auto p:units(E,255))
      C[{project(coord(p->val,2,6)),sums(*p,2,6,255)}].push_back(p);
   for(auto p:units(E,102))if(p->sg==2){
       for(auto t:C[{project(coord(p->val,2,6)),sums(*p,2,6,254)}]){
          if(spec.removes({4,2,separator(t->code),p->code!=t->code}))continue;
          for(int W=-3;W<=3;W++){
             bool ok=true;
             for(int g=1;g<8&&ok;g++){
                F a=p->y[g],c=t->y[g];
                for(int l=0;l<2;l++){
                   F y=4*c+W*(a-act(1,a));
                   for(int h=0;h<4;h++)y=y-act(h,c);
                   if(residue(y,16<<l)!=F{}){ok=false;break;}
                   a=times2(a,a,32);c=times2(c,c,32);
                }
             }
             if(ok)return true;
          }
       }
   }
   return false;
}
constexpr Profile cases[9]={
   {24,32,0,16,16,16,16,32,0,32,0,16,16,-16,16,8,-12},
   {24,32,0,32,0,16,16,32,0,16,16,32,0,-16,16,8,-12},
   {28,16,16,32,0,16,16,32,0,32,0,16,16,-8,24,-8,-4},
   {28,32,0,16,16,16,16,32,0,16,16,32,0,-16,24,-8,-4},
   {28,32,0,16,16,16,16,32,0,16,16,32,0,-16,24,0,-8},
   {28,32,0,16,16,16,16,32,0,16,16,32,0,-16,24,8,-8},
   {28,32,0,16,16,16,16,32,0,16,16,32,0,-8,24,0,-8},
   {32,20,12,28,4,16,16,16,16,32,0,32,0,-16,32,-16,0},
   {32,24,8,16,16,16,16,16,16,32,0,32,0,-16,32,-16,0},
};
struct LowUnits:Visitor{
 Reduction& initial;
 map<pair<Basis,Profile>,Grouped> cache;
 explicit LowUnits(Reduction&R):initial(R){}
 const vector<LowRecord>* rows=nullptr;
 int index=0,total=0,passed=0,last=-1,lastp=-1;
 array<int,9>hits{};
 Tri<21> H{M};
 bool tested=false;
 bool prefix(const Prefix&p)override{
    auto&r=rows->at(index++);assert(p.id==r.id&&p.E==r.E);
    tested=false;
    int t=modes(r);k=probe::inv[t%10];
    if(last!=r.id||lastp!=t){H=common(p.b);last=r.id;lastp=t;}
    return true;
 }
 void visit(const Assignment&s)override{
    ++total;
    auto&r=rows->at(index-1);int p=modes(r);auto m=profile(r);
    auto[it,fresh]=cache.try_emplace({s.E,m},p,s.E,initial.table[m]);
    auto&Z=it->second.tags;if(Z.empty())return;
    ++passed;assert(!r.p[7]);
    int h=find(begin(cases),end(cases),m)-begin(cases);
    assert(h<9);++hits[h];
    for(auto [mask,l,n3,n5,equal]:Z){
       if(h==0)assert(p==27&&mask==150&&l==4&&n5);
       else if(h==2)assert(p==27&&mask==150&&l==1&&n3);
       else if(h<=6)assert(p==23&&mask==60&&l==4&&n5&&!equal);
       else assert(p==26&&mask==102&&l==2&&n3);
    }
    if(h==2&&!tested){
        SearchRows g(r,H);
        assert(grid(g)%64==0);
        tested=true;
    }
    if(h>=7&&fresh)assert(!repeated26(s.E,initial.table[m]));
 }
 void run(istream&in){
    auto O=basefour::orders(5,2);assert(O.size()==7418);
    LowRecord r;map<int,vector<LowRecord>> G;
    int all=0,n=0;ll lifts=0;
    while(r.read(in)){
       ++all;int p=modes(r);
       if(!p||p==36)continue;
       for(auto t:initial.apply(r))if(t.type==4){
          G[r.id].push_back(r);++n;lifts+=r.ny;break;
       }
    }
    assert(all==14151&&in.eof());
    cout<<"Short "<<n<<" "<<lifts<<endl;
    Counts c{};Bounds32 cost;
    for(auto&[id,R]:G){
       rows=&R;index=0;low120::replay(2,O.at(id),R,cost,c,*this);
       assert(index==int(R.size()));
    }
    cout<<"Signed "<<total<<" "<<passed<<" "<<cache.size()<<endl;
    cout<<"Cases";for(auto n:hits)cout<<" "<<n;cout<<endl;
 }
};
}
#ifndef OCTMULTIEIGHTSHORT_INCLUDE
int main(int n,char**c){
    assert(n==2);
    low120::init();short120::setup_short();
    ifstream in(c[1]),f("octmultiregular.txt");assert(in&&f);
    reg120::Reduction B(f);
    short120::LowUnits h(B);h.run(in);
}
#endif
