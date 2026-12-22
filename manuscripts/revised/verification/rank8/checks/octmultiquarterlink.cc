// Propagation of all induction ratios on the four quarter columns.
// C++17 with assertions. Inputs: projections, frame records and third records.
#define OCTMULTIQUARTERPROPAGATE_INCLUDE
#include "octmultiquarterpropagate.cc"
namespace quarterlink120{
using namespace twins120;
using twins120::Low;
using twins120::Traits;
using twins120::XList;using twins120::Datum;
using twins120::PS;
struct Input:quarterprop120::Source{
    Input(const char*prefix,const char*frame,const char*third):Source(prefix,frame){
        ifstream in(third,ios::binary);A.clear();Signed a;
        while(a.read(in))A.push_back(a);assert(in.eof()&&A.size()==4456);
    }

    template<class Fun>void each(Fun fn){
        for(int j=0;j<int(A.size());j++){
            auto&a=A[j];auto&r=L.at(a.pos-1);auto b=mass(r);int m=b[5]/8;
            int w=3,e=index(j,w);if(e<0)continue;
            Low u=system(e,j);if(m==1&&exact(u,60)>=7)continue;
            Traits t(r,a,w);t.tighten(u);

            fn(m,u,t);
        }
    }
};
static int weight(const Datum&d,int g){
    int r=0;for(int i=2;i<6;i++)r+=sign(label[i],g)*d.t[i];
    return r;
}

using MS=map<int,int>;
MS masks(){
 MS M;
 for(int h=1;h<256;h+=2){
    bool ok=1;for(int i=1;i<8;i++)if(h>>i&1)for(int j=1;j<i;j++)if((h>>j&1)&&!(h>>(i^j)&1))ok=0;
    if(!ok||h&4)continue;
    for(int i=2;i<6;i++){
       int m=0;for(int j=1;j<8;j++){
         bool good=1;for(int k=1;k<8;k++)if(h>>k&1&&sign(j^label[i],k)<0)good=0;
         if(good)m|=1<<j;
       }
       M[m]=8/__builtin_popcount(h);
    }
 }
 return M;
}
int first(const Datum&r){for(int i=2;i<6;i++)if(r.t[i])return i;return 6;}
U l0(Z z){return z.a+z.c;}
U l1(Z z){return z.b+z.d;}
int code(Mat &Y,int g){
 Z a=Y[g].inv();int c=0;
 for(int h:{1,4,5}){
    Z v=a*Y[h^g]-Z{U(sign(4,h))};assert(v.div(2)); c=4*c+((l0(v)&2)+(l1(v)>>1&1));
 }
 return c;
}
// Keep one member of each dyadic pair.
struct Test{
  int cost[4]{};
  Mat y{};
  vector<int>G,c;
  int R[8][4]{};
  Test(const Datum&d){
   y=local_row(d.x);for(auto&s:y)s=four120::Pair::shrink(s,d.n);
   for(int i=2;i<6;i++)cost[i-2]=d.s*d.t[i]*d.t[i];
   int seen=0;
   for(int g:{0,1,4,5})if(!(seen>>g&1)){
      G.push_back(g);c.push_back(code(y,g));
      assert(code(y,g^2)==c.back());
      for(int h=0;h<8;h++){
         bool ok=true;
         for(int k=1;k<8;k++)if((d.mask>>k&1)&&sign(k^label[first(d)],h)<0)ok=false;
         if(ok)seen|=(1<<(g^h))|(1<<(g^h^2));
      }
      int i=0;for(int h:{0,1,4,5}){int z=weight(d,g^h);assert(!(z&1));R[g][i++]=z/2;}
   }
   assert(int(G.size())==d.s/2);
  }
};

// Eight simultaneous linear combinations modulo 64.
struct Hash {
 using L=uint64_t;
 L a=0,b=0;
 static constexpr L M=0x003f003f003f003fULL;
 bool operator<(const Hash&x)const{return tie(a,b)<tie(x.a,x.b);}
 Hash operator+(Hash x)const{return {(a+x.a)&M,(b+x.b)&M};}
 Hash operator-(Hash x)const{return {(a+(M+0x0001000100010001ULL)-x.a)&M,(b+(M+0x0001000100010001ULL)-x.b)&M};}
 void add(Hash x,int w){a=(a+x.a*(w&63))&M;b=(b+x.b*(w&63))&M;}
 static Hash gen(U &s){
    Hash v{};for(int k=0;k<4;k++){
       s=s*1664525u+1013904223u;v.a=v.a*65536+(s>>26);
       s=s*1664525u+1013904223u;v.b=v.b*65536+(s>>26);
    }return v;
 }
 void point(int g,int w,const Mat&y,int h){
    if(!w)return;
    static Hash T[8][8][10];static int sw=0;
    if(!sw){U seed=5451321;for(auto&r:T)for(auto&c:r)for(auto&u:c)u=gen(seed);sw=1;}
    Z v=y[h].inv();
    for(int k=1;k<8;k++){
       Z z=v*y[h^k]-Z{U(sign(4,k))};assert(z.div(2));
       Z u=z*z;
       int j=0;for(U x:{z.a,z.b,z.c,z.d})add(T[g][k][j++],w*2*int(x&31));
       for(U x:{u.a,u.b,u.c,u.d})add(T[g][k][j++],w*int(x&63));
       int x=(l0(z)&31)/2,m=(l1(z)&31)/2;
       add(T[g][k][8],w*4*x*x);add(T[g][k][9],w*4*m*m);
    }
 }
};
struct Piece{
   int q=0,x=0,c=0;
   Hash h;
   Piece operator+(const Piece&b)const{return {q+b.q,x+b.x,c+b.c,h+b.h};}
};
Piece row(const Datum&d,const Test&z,int i){
 Piece p{d.s*d.t[i]*d.x[i],d.s*d.x[i]*d.x[i],d.t[i]*d.t[i]*d.s,{}};
 for(int a:z.G)for(int y:{a,a^2})for(int g:{0,1,4,5}){
    int w=weight(d,g^y)/2;
    p.h.point(g,w*sign(label[i],y)*d.t[i],z.y,y);
 }
 return p;
}
Hash target(const Traits&t,int i){
 Hash y;
 for(int g:{0,1,4,5})for(int z=0;z<8;z++){
    int w=16*(z==g);for(int j=2;j<6;j++)w-=sign(label[j],z^g)*(t.b[j]/8);
    assert(!(w%2));y.point(g,-(w/2)*(2+(2-t.b[i]/8)*sign(label[i],z)),t.C,z);
 }
 return y;
}
// At equal mixed product and moment vector keep minimum square cost.
struct Bag{
 using Q=pair<int,Hash>;
 map<Q,int>D;
 void put(const Piece&p){auto[it,f]=D.try_emplace({p.q,p.h},p.x);if(!f)it->second=min(it->second,p.x);}
 bool match(const Traits&t,int i,const Hash&y,const Piece&p)const{
    auto it=D.find({t.xt[i]-p.q,y-p.h});
    return it!=D.end()&&it->second+p.x<=t.xn[i];
 }

};
struct Classes{
  vector<Piece>B;
  Bag R;
  void add(const Piece&p){if(p.c==8)R.put(p);else{assert(p.c==4);B.push_back(p);}}
  void finish(){for(auto&a:B)for(auto&b:B)R.put(a+b);}
};

void run(const char*prefix,const char*frame,const char*third){
    Input A(prefix,frame,third);
    array<ll,8> totals{};
    A.each([&](int m,const Low&u,const Traits&t){
    ++totals[0];
    static auto ms=masks();
    int n=0;
    vector<Datum> data;
    map<int,Classes>T[4];map<Datum,int>A0;
    for(int i=2;i<6;i++){
       XList B(t,i);for(auto[p,s]:ms)if(p>>label[i]&1)B.begin(u,p,s);
       for(auto&d:B.rows)if(first(d)==i&&d.n%4==0){
         auto z=Test(d);for(int q:z.c)assert(q==z.c[0]);
         if(*max_element(z.cost,z.cost+4)>8)continue;
         ++n;int v=z.c[0];
         data.push_back(d);
         if(d.t[2]==1&&d.t[3]==1&&d.t[4]==1&&d.t[5]==2-m&&v)A0[d]=v;

       }
    }
    totals[1]+=n;totals[2]+=A0.size();
    for(int i=2;i<6&&!A0.empty();i++){
       auto&L=T[i-2];
       set<int> allowed{0};
       for(auto&[d,v]:A0)allowed.insert(v);
       for(auto&d:data)if(d.t[i]){
           Test z(d);int v=z.c[0];
           if(allowed.count(v))L[v].add(row(d,z,i));
       }
       for(auto&[v,C]:L)C.finish();
       Hash y=target(t,i);auto&N=L[0].R;
       for(auto it=A0.begin();it!=A0.end();){
         auto&[d,v]=*it;Piece p=row(d,Test(d),i);bool pass=false;
         for(auto&[key,x]:L[v].R.D)if(key.first==8*t.X[i]-(3-t.b[i]/8)*p.q&&N.match(t,i,y,p+Piece{key.first,x,8,key.second})){pass=true;break;}
         if(pass)it++;else it=A0.erase(it);
       }
       totals[i+1]+=A0.size();
    }

    // Split the x_12 cost over all active types at each row.
    // Match again, minimizing the share for this type on both parts.
    for(auto&[d,v]:A0){
       int need=12*8*d.x[0]*d.x[0];
       for(int i=2;i<6;i++){
           Classes Q,B;
           for(auto&l:data)if(l.t[i]){
              int n=0;for(int h=2;h<6;h++)if(l.t[h])n++;
              auto p=row(l,Test(l),i);
              p.x=(12/n)*l.s*l.x[0]*l.x[0];
              int c=Test(l).c[0];
              if(c==v)Q.add(p);else if(!c)B.add(p);
           }
           Q.finish();B.finish();int best=10000000;
           auto p=row(d,Test(d),i);auto y=target(t,i);auto&N=B.R;
           for(auto&[key,x]:Q.R.D)
              if(key.first==8*t.X[i]-(3-t.b[i]/8)*p.q&&
                 N.D.count({t.xt[i]-p.q-key.first,y-p.h-key.second}))
                 best=min(best,x+N.D.at({t.xt[i]-p.q-key.first,y-p.h-key.second}));
           need+=best;
       }
       if(need<=12*t.xn[0])++totals[7];
    }
    });
    cout<<"Selection";for(ll v:totals)cout<<" "<<v;cout<<endl;
    assert(!totals[7]);
}
}
#ifndef OCTMULTIQUARTERLINK_INCLUDE
int main(int n,char**v){
    assert(n==4);quarterlink120::run(v[1],v[2],v[3]);
}
#endif
