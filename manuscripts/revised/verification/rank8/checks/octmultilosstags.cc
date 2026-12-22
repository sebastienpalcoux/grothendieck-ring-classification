// Smaller completed pairs with a loss at five. Assertions enabled.
// Supply catalog, signed stream, alternatives, metadata and shape mask file.
#define OCTMULTILOSSPAIR_INCLUDE
#include "octmultilosspair.cc"
#define OCTMULTIPAIRTAGS_INCLUDE
#include "octmultipairtags.cc"

namespace losstags120 {
using namespace losspair120;
using losspair120::mode;
using losspair120::Bank;
using losspair120::Part;
using mirror120::Profile;
using mirror120::Key;
using pairtags120::Batch;
using pairtags120::repeated_group;
using dual120::Shape;
using symmetric120::compatible;

bool positive(const Basis&O,const LowRecord&r,int l){
    Low t;t.parity(O,Basis{});t.known(r.p);
    Low::Row z{};z[16]=1;z[14+indexof(l)]=U(-1);t.T.add(z);
    return t.divisible(64);
}
Shape tags(const Part&a,int i,int j){
    mirror120::Part p{};
    p.h=a.h;p.n=a.n;p.key=a.key;p.x=a.x;
    return dual120::tags(p,i,j);
}
template<class Fn>
void each(const Bank&u,const Profile&t,Fn fn){
    for(auto&[m,A]:u.half){
        Key n=t.t.minus(m);if(n<m)continue;
        auto b=u.half.find(n);if(b==u.half.end())continue;
        for(auto&x:A)if(t.ok(x.x))for(auto&y:b->second)if(t.ok(x.x+y.x)){
            Shape a=tags(x,u.i,u.j),d=tags(y,u.i,u.j);
            a.insert(a.end(),d.begin(),d.end());sort(a.begin(),a.end());
            fn(a,x,y);
        }
    }
}
int position(int h,const Shape&a){
    auto s=pairtags120::steps(h);
    int k=find(s.begin(),s.end(),a)-s.begin();assert(k<14);
    return k;
}

void run(const char*src,const char*file,const char*flags,const char*info,const char*bits){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto O=basefour::orders(5,0);
    auto L=catalog(src);
    ifstream f(file,ios::binary),g(flags,ios::binary);assert(f&&g);
    vector<Signed> A;vector<int> M;
    map<int,map<F,vector<int>>> pos;
    Signed a;
    while(a.read(f)){
       int k=g.get();assert(k==0||k==2||k==4||k==6);
       if(k&2)pos[a.pos][column(L.at(a.pos-1),a)].push_back(A.size());
       A.push_back(a);M.push_back(0);
    }
    assert(f.eof()&&g.get()<0&&A.size()==169098);
    ofstream ot(info);assert(ot);
    map<pair<int,Basis>,Batch> B;
    map<F,int> sums;int kept=0,before=0,lines=0;
    for(auto&[p,X]:pos){
       auto&r=L.at(p-1);int l=mode(r);assert(l);
       int h=l==3?3:9;
       auto&v=B.try_emplace({h,r.E},r.E,h).first->second;
       bool plus=positive(O.at(r.id),r,l);
       set<F> choices;for(auto&[x,J]:X)choices.insert(x);
       Bank u(h,r,O.at(r.id),choices,false);
       int all=0;auto seq=pairtags120::steps(h);
       map<Profile,int> table;
       for(auto&item:u.tests){
          auto&t=item.first;
          auto&k=table[t];
          each(u,t,[&](const Shape&a,const Part&b,const Part&c){
              if(v.answers(a).empty())return;
              int n=find(seq.begin(),seq.end(),a)-seq.begin();assert(n<14);
              if(k>>n&1)return;
              if(compatible(t,{b.block.row[0],b.block.row[1],
                               c.block.row[0],c.block.row[1]}))k|=1<<n;
          });
          all|=k;
       }
       for(auto&[x,J]:X){
          int m=table.at(u.view(r,x));
          for(int i:J)M.at(i)=m;
          sums[F{l,v.ind,plus,bool(m)}]+=J.size();
          before+=J.size();if(m)kept+=J.size();
       }
       for(int k=0;k<14;k++)if(all>>k&1){
          auto&t=seq[k];
          ot<<p<<" "<<l<<" "<<v.ind<<" "<<k<<" "<<(plus&&k<10);
          for(auto c:v.answers(t)){
             bool same=c[0]==c[1]&&repeated_group(v,t,c[0]);
             for(int x:c)ot<<" "<<x;
             ot<<" "<<same;
          }
          ot<<"\n";++lines;
       }
    }
    ofstream o(bits,ios::binary);assert(o);
    for(int k:M){o.put(char(k&255));o.put(char(k>>8));}
    o.close();ot.close();assert(o&&ot);
    cout<<"Tags "<<pos.size()<<" "<<B.size()<<" "<<before<<" "<<kept<<" "<<lines<<endl;
    for(auto&[k,c]:sums)
        cout<<"Loss "<<k[0]<<" "<<k[1]<<" "<<k[2]<<" "<<k[3]<<" "<<c<<endl;
}
}

#ifndef OCTMULTILOSSTAGS_INCLUDE
int main(int argc,char**argv){
    assert(argc==6);
    losstags120::run(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
