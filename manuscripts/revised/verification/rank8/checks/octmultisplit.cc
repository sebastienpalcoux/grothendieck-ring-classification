// The stable input of support four at dyadic valuation seven.
// C++17 with assertions. Inputs of octmultisection and octmultitriple,
// outputs in the same text and binary formats respectively.
#define OCTMULTITRIPLE_INCLUDE
#include "octmultitriple.cc"
namespace split120 {
using namespace section120;
using namespace low120;
using lift120::Signed;

// Weight A=128(R_2)_{0,0} to precision 64, and M=32(1-b12-b60).
F weight(const LowRecord&r,const Signed&p){
   F t{};
   for(int i=0;i<6;i++)t[i]=2*p.xy[i+6];
   assert(r.p[9]==D);
   t[6]=t[7]=32;
   Z z{};
   for(int k=0;k<4;k++){
      int v=inner_product(D0[k].begin(),D0[k].end(),t.begin(),0);
      assert(!(v%8));z=z+four120::root[k]*U(v/8);
   }
   return residue(four120::Space::cv(z),64);
}
int mass(const LowRecord&r){
   assert(!(r.p[12]%2048||r.p[13]%2048));
   int m=32-(r.p[12]+r.p[13])/2048;
   assert(!(m%2));return m;
}
// Coordinates in 1,phi of the relative trace divided by four.
int a00(F d){return d[0]+2*d[2];}
int a04(F d){return d[4]+2*d[6];}
F fourth(F d,int m){
   assert(!((m*d[2])%32)&&!((m*d[6])%32));
   int a=-m*d[2]/32,b=-m*d[6]/32;
   return F{a00(d)-2*a,0,a,0,a04(d)-2*b,0,b,0};
}

Lattice recover(const Basis&E){
   Lattice K(32);
   for(auto v:kernel(doubled(E),255))K.add(v);
   assert(dual(K)==E);
   for(auto v:K.a)if(res(v)==1){
       auto R=scale(K,power(residue(v,32),191,32),32);
       assert(R.contains(::one)&&RP::closed(R));
       return orth(R);
   }
   assert(false);return K;
}
Lattice linear(Lattice N,F A){
   for(int g=0;g<8;g++){
      auto a=residue(act(g,A),32);
      F x{},y{};
      for(int i=0;i<8;i++){
          auto t=prod(a,basis[i]);x[i]=a00(t);y[i]=a04(t);
      }
      N.add(x);N.add(y);
   }
   auto L=orth(N);
   assert(L.contains(::one)&&RP::closed(L));
   return L;
}
Lattice parity(const Lattice&L,F A,int m){
   Lattice H(2);
   for(int g=0;g<8;g++){
      F x{},y{};
      for(int i=0;i<8;i++){
          F d=residue(act(g,L.a[i]),64),w=fourth(d,m);
          w=times2(w,w,2);
          auto t=times2(A,times2(d,d,64),64);
          for(int j=0;j<8;j++)if(j%4)assert(w[j]==0);
          assert(!(a00(t)%32)&&!(a04(t)%32));
          x[i]=a00(t)/32-w[0];y[i]=a04(t)/32-w[4];
      }
      H.add(x);H.add(y);
   }
   auto K=orth(H);
   Lattice Y(32);for(auto r:K.a){
       F x{};for(int i=0;i<8;i++)x=x+r[i]*L.a[i];Y.add(x);
   }
   for(auto r:L.a)Y.add(2*r);
   assert(Y.contains(::one)&&RP::closed(Y));
   return Y;
}

// Use the two unramified coefficients of 128c_0 as in octmultiupper.
F column(const LowRecord&r,const Signed&p,int i){
   static gp::Project P;
   assert(!(r.p[8]%2048));
   F z=32*P.H[i][7]+(r.p[8]/2048)*P.H[i][6];
   for(int h=0;h<6;h++)z=z+p.xy[h]*P.H[i][h];
   for(auto&c:z){assert(!(c%8));c=(c/8)&31;}
   return z;
}
struct Reduce{
   Lattice N;
   vector<Lattice> sets;
   map<pair<F,int>,int> byY;
   map<tuple<int,F,F>,int> byX;
   map<Basis,int> keys;
   explicit Reduce(const Basis&E):N(recover(E)){}
   int which(F y,int m){
      auto[it,f]=byY.emplace(make_pair(y,m),-1);
      if(f){
         auto T=parity(linear(N,y),y,m);
         auto[i,b]=keys.emplace(T.a,sets.size());if(b)sets.push_back(T);
         it->second=i->second;
      }
      return it->second;
   }
   int find(const LowRecord&r,const Signed&p,map<Basis,int>&index,vector<Basis>&E){
       int n=which(weight(r,p),mass(r));
       F z=column(r,p,0),h=column(r,p,1);assert(res(z)==1);
       auto[it,f]=byX.emplace(make_tuple(n,z,h),-1);
       if(f){
           auto K=scale(sets[n],z,32);
           assert(K.contains(h));
           for(int g=1;g<8;g++)assert(K.contains(act(g,z)));
           auto T=dual(K);
           Lattice L(32);for(auto&b:T)L.add(b);
           for(auto&b:r.E)assert(L.contains(b));
           auto[i,b]=index.emplace(T,E.size());if(b)E.push_back(T);
           it->second=i->second;
       }
       return it->second;
   }
};

// Return 4 if beta fails its induction test. Otherwise repeat the sparse test.
int status(const Basis&E){
    if(!induction(doubled(E)).each([](F z){return six120::C.good(z,0,true);}))
       return 4;
    return sparse120::status(E,0);
}
void run(string src,string path,string dest,string out){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    uppermom::powers.init();uppermom::cosets.init();
    auto R=lift120::records(src.c_str());ifstream f(path,ios::binary);assert(f);
    map<Basis,int> index;vector<Basis> E;
    map<Basis,Reduce>N;vector<int> st;
    array<int,5> latt{},hits{};
    int n=0,target=0,change=0,keep=0;
    map<pair<int,int>,int> where;
    vector<LowRecord> P;
    set<Basis> lattices;
    set<int> orders;
    ofstream dst(out,ios::binary);assert(dst);
    Signed p;
    while(p.read(f)){
       ++n;
       auto&r=R.at(p.pos-1);int k=-1;
       if(r.p[9]==D&&!r.p[2]){
           assert(!r.p[0]&&!r.p[1]&&!r.p[7]);
           auto&Q=N.try_emplace(r.E,r.E).first->second;
           k=Q.find(r,p,index,E);
           target++;change+=E[k]!=r.E;
           if(k==int(st.size())){
              st.push_back(status(E[k]));
              latt.at(st[k])++;
           }
           hits.at(st[k])++;
           if(st[k]!=0&&st[k]!=3)continue;
       }
       auto[it,b]=where.emplace(make_pair(p.pos,k),P.size());
       if(b){
           P.push_back(r);auto&u=P.back();
           if(k!=-1)u.E=E[k];
           u.nx=p.pos;u.ny=0; // old index, count of retained lifts
           orders.insert(u.id);lattices.insert(u.E);
       }
       P[it->second].ny++;p.pos=1+it->second;p.write(dst);keep++;
    }
    dst.close();assert(dst&&f.eof()&&n==4257086);
    ofstream t(dest);
    for(auto&r:P)r.write(t);
    t.close();assert(t);
    cout<<"Split "<<target<<" "<<change<<" "<<E.size()<<endl;
    for(int i:{4,0,1,2,3})cout<<"Test "<<i<<" "<<latt[i]<<" "<<hits[i]<<endl;
    cout<<"Split left "<<P.size()<<" "<<orders.size()<<" "<<lattices.size()<<" "<<keep<<endl;
}
}
#ifndef OCTMULTISPLIT_INCLUDE
int main(int argc,char**argv){
   assert(argc==5);
   split120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
