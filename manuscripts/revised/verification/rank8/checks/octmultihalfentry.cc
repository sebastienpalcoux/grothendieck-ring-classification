#define OCTMULTIHALFPAIR_INCLUDE
#include "octmultihalfpair.cc"
namespace quarter120 {
// The cases of two half masses with the remaining first minimum.
// The implementation retains the input if more than the allowed
// amount of work would be required for its multiset test.
struct Cover{
    const Basis&E;
    explicit Cover(const Basis&e):E(e){}
    map<array<int,4>,bool> cache;
    bool possible(int n,int mask,int size,int unit){
        auto[it,add]=cache.try_emplace({n,mask,size,unit},false);
        if(!add)return it->second;
        if(n==2){
           for(auto [z,k]:glob::op(E,254,2).zs){
               int c=colour(z,2).code;
               assert(c!=163&&c!=165);
           }
           return false;
        }
        if(n>10||(n&1))return it->second=true;
        // The stabilizer is a subgroup of the binary group. A
        // singleton can only have index two and misses at three.
        for(int d=1;d<256;d+=2){
           int s=8/__builtin_popcount(d);
           if(s>size||s<=1||s%unit)continue;
           bool group=true;
           for(int g=0;g<8;g++)if(d>>g&1)
              for(int h=0;h<8;h++)if((d>>h&1)&&!(d>>(h^g)&1))group=false;
           if(!group)continue;
           int m=0;
           for(int k=1;k<8;k++){
              bool ok=true;
              for(int g=0;g<8;g++)if((d>>g&1)&&sign(2^k,g)<0)ok=false;
              if(ok)m|=1<<k;
           }
           if((mask&m)!=mask||__builtin_popcount(m)<=1)continue;
           if(n>=8&&s==8)return it->second=true;
           for(const auto&[z,sg]:glob::op(E,m,n).zs){
               int c=colour(z,n).code;
               if(c==163||c==165)return it->second=true;
           }
        }
        return false;
    }
};
struct Response:Fit{
    Test&g;
    Cover&f;
    bool simple=false,other=false,pass=false;
    Response(const Rows&t,Test&g,Cover&f):Fit(t),g(g),f(f){lim=120000;}
    void save(const Node&a)override{
       bool common=true,pair=true;
       map<int,int> m;
       for(int i:a.ix){
          auto&y=t.rows[i];++m[i];
          if(y.a!=64||y.b!=64)common=false;
          if(y.a+y.b!=128||abs(y.a-y.b)!=128)pair=false;
       }
       if(common||pair){
          int v=pair?g.split(a.ix,t):g.assign(m,t);
          assert(!(v&1)||t.S.a[42]==16384);
          simple=true;
          return;
       }
       other=true;
       for(auto [i,h]:m){
          auto&y=t.rows[i];
          if(y.a&&f.possible(y.n,required(y),y.size*h,y.size)){
             pass=true;work=lim+1;return;
          }
       }
    }
};
struct Lift{
    map<int,G23> C;
    map<Basis,Test> tests;
    map<Basis,Cover> covers;
    int kept=0,first=0,second=0,third=0,simple=0,other=0;
    set<int> positions,orders,special;
    set<Basis> lat;
    bool check(const Entry&r,const Basis&o,Vac&v){
       if(r.u[46]!=32768||r.u[26]||r.u[48]||r.u[50]||r.u[52])return true;
       auto i=C.find(r.id);
       if(i==C.end())i=C.emplace(r.id,common(o)).first;
       Stable S(r.u,2,v);
       FSpace H(5,S);assert(H.lambda()&&H.gamma());
       Rows t(r.u,S,H,i->second,r.E);assert(t.calls<=t.L&&t.div==14);
       Mat c=S.C;for(auto&z:c)z=z.divide(11);
       vector<Orbit> rows;
       for(auto&y:t.rows){
          if(y.a==128&&y.b==128)continue;
          int low=measure2(y,c);
          if(low<8||(((y.a+y.b)%128||(y.a-y.b)%128)&&low<12))continue;
          rows.push_back(y);
       }
       t.rows.swap(rows);
       auto&g=tests.try_emplace(r.E,r.E).first->second;
       auto&l=covers.try_emplace(r.E,g.E).first->second;
       for(auto&[z,k]:glob::op(r.E,255,2).zs){
           int d=colour(z,2).code;assert(d==163||d==165);
       }
       Response a(t,g,l);a.run();
       if(a.pass)++second;
       else if(a.work>a.lim)++third;
       else{
           ++first;simple+=a.simple;other+=a.other;return false;
       }
       special.insert(r.position);
       return true;
    }
    void replay(istream&input,ostream&out){
       prepare();six120::C.init();
       auto O=basefour::orders(5,2);
       Vac v(32,Basis{},Gram(32,Basis{},{}),3);
       Entry r;
       while(r.read(input))if(check(r,O.at(r.id),v)){
           r.write(out);++kept;orders.insert(r.id);
           positions.insert(r.position);lat.insert(r.E);
       }
       assert(input.eof()&&out);
       cout<<"Reduction "<<first<<" "<<second<<" "<<third<<" "<<special.size()<<endl;
       cout<<"Cases "<<simple<<" "<<other<<endl;
       cout<<"Left "<<kept<<" "<<positions.size()<<" "<<orders.size()<<" "<<lat.size()<<endl;
    }
};
}
#ifndef OCTMULTIHALFENTRY_INCLUDE
int main(int argc,char**argv){
   assert(argc==3);
   ifstream f(argv[1]);assert(f);
   ofstream out(argv[2]);assert(out);
   quarter120::Lift s;s.replay(f,out);
}
#endif
