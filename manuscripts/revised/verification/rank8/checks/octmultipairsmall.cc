// Proper groups among the three further pairs. C++17 with assertions.
// Input: catalog, signed stream, flag, shape and signature tables from
// octmultipairtags. Output: signed stream and remaining flags.
#define OCTMULTIMATCHMIX_INCLUDE
#include "octmultimatchmix.cc"
namespace pairsmall120 {
using namespace matchgram120;
using matchgram120::Part;
using matchgram120::Rows;
using matchgram120::Profile;
using matchgram120::Match;
using matchgram120::Local;
using matchgram120::Mix;
using matchgram120::Codes;
using matchgram120::A3;
using mirror120::Block;

struct Answers{
   map<pair<int,int>,set<A3>> table;
   explicit Answers(const char*text){
      ifstream in(text);assert(in);
      for(string line;getline(in,line);){
         istringstream s(line);int p,k,a,b,c,d;A3 y;
         assert(s>>p>>k>>a>>b>>c);
         auto&T=table[{p,k}];
         while(s>>y[0]>>y[1]>>y[2]>>d){
            T.insert(y);
            if(k==0||k>=3){swap(y[0],y[1]);T.insert(y);}
         }
         assert(s.eof()&&!T.empty());
      }
      assert(in.eof()&&table.size()==509);
   }
};

// Add the n=0 rows for stabilizer generator 6.
void zero_rows(Rows&l,const LowRecord&r,const Basis&O){
   assert(l.h==3);
   System P;P.parity(O,r.E);P.known(r.p);
   mirror120::RowSearch T(P,l.i,l.j,6);
   T.run([&](F x,const Mat&c,int n){
      if(n)return;
      Part a{};a.a=int(l.rows.size());a.b=-1;
      a.key.x=2*x[l.u];a.key.y=2*x[l.v];
      for(int i=0;i<7;i++)a.cost[i]=2*x[i]*x[i];
      l.rows.push_back({192,x});
      a.block.set(c,6,l.i,l.j,0);a.key.v=a.block.sum;
      l.halves[a.key].push_back(a);
   });
}

// For these rows the two radical sums are tested modulo 32.
// Leave both high bits free, retaining modulus 64 in the storage.
void zero_classes(Mix&M){
    auto&b=M.G.get(192);
    auto initial=b.list;
    for(int i=0;i<int(initial.size());i++){
       for(int k=1;k<4;k++){
          auto r=b.keys[i];r.x^=32*(k&1);r.y^=16*(k&2);
          int j=b.add(r);
          auto&v=b.list[j];v.insert(v.end(),initial[i].begin(),initial[i].end());
       }
    }
}

struct Test {
    Mix M;
    using Triple=tuple<const Codes*,const Codes*,const Codes*>;
    map<Triple,set<A3>> memo;
    Test(const Basis&E,int h):M(E,h){if(h==3)zero_classes(M);}
    const set<A3>& codes(const Codes&X,const Codes&Y,const Codes&T){
       if(X.t>Y.t)return codes(Y,X,T);
       auto[it,fresh]=memo.try_emplace(make_tuple(&X,&Y,&T));
       auto&ans=it->second;
       if(!fresh||X.lambda!=Y.lambda)return ans;
       for(auto&u:T.data)for(auto&v:X.data){
          auto&a=v.first;
          if((a.q[0]&0x5555)!=u.first.q[0])continue;
          int r=M.G.want(u.first.r,X.t,a.r,Y.t);
          if(r<0)continue;
          auto p=Y.data.find({r,u.first.z-a.z,a.q});
          if(p==Y.data.end())continue;
          for(int x:v.second)for(int y:p->second){
             if(X.t==7)ans.insert({x/32,x%32,y});
             else ans.insert({x,y,-1});
          }
       }
       return ans;
    }
    static bool check(const Local&x,const Rows&l){
       int a=x.x[l.u],b=x.x[l.v];
       return !((a+b)%32)&&!((a-b)%32);
    }
    int scan(const Rows&l,const LowRecord&r,const F&x,int tags,Answers&A,int p){
       Profile P(r,l.i,l.j,x);
       auto&S=M.get({256,x});
       int answer=0;
       auto ss=tag120::shapes(l.h);
       for(int d:{0,4,8,12})ss.push_back({192,192+d});
       static const mirror120::Weight W;
       for(auto&[t,L]:l.halves){
          auto v=P.t.minus(t);if(v<t)continue;
          auto y=l.halves.find(v);if(y==l.halves.end())continue;
          for(auto&a:L)if(P.ok(a.cost))for(auto&b:y->second)if(P.ok(a.cost+b.cost)){
             auto&X=l.rows[a.a];auto&Y=l.rows[b.a];
             vector<int> z={X.t,Y.t};
             if(a.b>=0)z.push_back(l.rows[a.b].t);
             if(b.b>=0)z.push_back(l.rows[b.b].t);
             sort(z.begin(),z.end());
             int k=find(ss.begin(),ss.end(),z)-ss.begin();
             if(!(tags>>k&1))continue;
             if((answer>>k&1)&&!(l.h==9&&k==3))continue;
             if(!W.good(P,{a.block.row[0],a.block.row[1],b.block.row[0],b.block.row[1]}))continue;
             auto&accepted=A.table.at({p,k});
             bool div=false;
             if(l.h==9&&k==3){
                assert(X.t==228&&Y.t==228);
                auto z=local_row(X.x)[0]-local_row(Y.x)[0];
                div=z.div(4)&&(!check(X,l)||!check(Y,l));
             }
             for(auto u:codes(M.get(l,a),M.get(l,b),S)){
                if(!accepted.count(u))continue;
                answer|=1<<k;if(l.h==9&&k==3&&!div)answer|=1<<14;break;
             }
             if(l.h!=9&&answer==tags)return answer;
          }
       }
       return answer;
    }
};
struct Lift{Signed a;int tags,k;};
void run(char**args){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   auto L=catalog(args[1]);auto O=basefour::orders(5,0);
   ifstream f(args[2],ios::binary),b(args[3],ios::binary),w(args[4],ios::binary);
   assert(f&&b&&w);Answers table(args[5]);
   vector<Lift> rows;
   map<pair<Basis,int>,map<int,vector<int>>> groups;
   Signed a;
   while(a.read(f)){
       int k=b.get(),u=w.get(),v=w.get();assert(k>0&&u>=0&&v>=0);
       int tags=u+256*v;assert(bool(tags)==bool(k&1));
       if(tags){
           auto&r=L.at(a.pos-1);int h=pairmask(r);
           assert(h==3||h==9);
           groups[{r.E,h}][a.pos].push_back(int(rows.size()));
       }
       rows.push_back({a,tags,k});
   }
   assert(rows.size()==181389&&f.eof()&&w.get()==-1&&b.get()==-1);
   map<int,array<int,3>> counts;
   for(auto&[key,D]:groups){
      int h=key.second;
      Test T(key.first,h);
      for(auto&[p,I]:D){
          auto&r=L.at(p-1);auto&o=O.at(r.id);
          map<F,int>X;
          bool zero=false;
          for(int i:I){auto&q=rows[i];X[column(r,q.a)]|=q.tags;zero|=q.tags>=1024;}
          Rows l(h,r,o,X);
          if(zero)zero_rows(l,r,o);
          for(auto&[x,m]:X)m=T.scan(l,r,x,m,table,p);
          Match M(r,l,o);
          for(int i:I){
             auto&q=rows[i];auto&u=counts[h];u[0]++;
             int k=q.tags&X.at(column(r,q.a));
             if(!k)continue;
             u[1]++;
             if(h==9){assert(k==8);if(X.at(column(r,q.a))>>14)u[2]++;continue;}
             assert(!(k&~48)&&r.p[11]==-32768);
             if(M.test(q.a,k))u[2]++;
          }
      }
   }
   for(auto&[h,c]:counts){
      cout<<"Further "<<h;for(int x:c)cout<<" "<<x;cout<<endl;
   }
   if(counts.at(3)[2]||counts.at(9)[2])return;
   ofstream out(args[6],ios::binary),flags(args[7],ios::binary);
   assert(out&&flags);
   set<int>P,I;set<Basis>E;int left=0,reg=0,eight=0;
   for(auto&q:rows)if(q.k&~1){
       auto&r=L.at(q.a.pos-1);
       P.insert(q.a.pos);I.insert(r.id);E.insert(r.E);
       reg+=bool(q.k&14);eight+=bool(q.k&32);++left;
       q.a.write(out);flags.put(char(q.k&~1));
   }
   out.close();flags.close();assert(out&&flags);
   cout<<"Small "<<reg<<" "<<eight<<" "<<left<<" "<<P.size()<<" "<<I.size()<<" "<<E.size()<<endl;
}
}
int main(int argc,char**argv){
   assert(argc==8);pairsmall120::run(argv);
}
