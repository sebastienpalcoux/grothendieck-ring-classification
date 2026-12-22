// Primitive entries with four odd quarter masses. C++17 with assertions.
// Arguments: projection catalog, input records and flags, output records and flags.
#define OCTMULTITWINS_INCLUDE
#include "octmultitwins.cc"
namespace fourmesh120{
using namespace twins120;
using twins120::Restrict;
using QFourPattern=std::array<int,4>;
using Types=std::set<QFourPattern>;
Types data(const Basis&E,const Basis&O,int b){
    int c=1;while((15LL*c*c+1)%8192)c+=4;
    four120::Tri<4>T(4096);
    auto add=[&](F z,int l){
        auto u=radical(z);
        for(int a:{-1,1})for(int b:{-1,1}){
            U x=32>>l;
            T.add({x*u[4],x*U(b)*u[5],x*U(-a*3*c)*u[6],x*U(-a*b*15*c)*u[7]});
            T.add({0,2*x*U(b)*u[5],2*x*U(-a*3*c)*u[6],0});
        }
    };
    for(auto v:E)add(v,0);
    for(auto v:O)for(int i=0;i<=5;i++){add(v,i);v=times2(v,v,8192);}
    T.reduce();
    // For N_i=32 times the four entries this system is modulo 4096.
    // It forces N_i even. Enumerate N_i/2 modulo the divided system.
    for(int i=0;i<4;i++){
       four120::RowU<4> r{};r[i]=2048;
       auto q=T;assert(!q.add(r));
    }
    Types V;
    for(int v=0;v<=11;v++)for(int y=0;y<=11;y++)for(int z=0;z<=11;z++)for(int t=-(v*y*z?19:0);t<=19;t++){
       int h=!!v+!!y+!!z+!!t,l=h==1?1:h==2?2:4;if(!h)continue;
       if(l*max({v*v,y*y,z*z})>128||t*t*l>b*128)continue;
       bool ok=true;
       for(auto x:T.A)if((x[0]*v+x[1]*y+x[2]*z+x[3]*t)&2047){ok=false;break;}
       if(!ok)continue;
       int val=-1;
       for(int a:{-1,1}){
          int p=v+a*y,q=z+a*t;
          if(!p&&!q){ok=false;break;}
          int d=ord2(p*p+q*q);
          if(val>=0&&val!=d){ok=false;break;}
          val=d;
       }
       if(ok)V.insert({v,y,z,t});
    }
    return V;
}
int classify(const Types&V,int b){
    const Types M{{8,0,8,0},{8,0,0,8},{0,8,8,0},{0,8,0,8}};
    if(V==M)return 0;
    Types A=M;
    for(int j=0;j<4;j++){
       QFourPattern a{};a[j]=8;A.insert(a);
    }
    A.insert({4,4,4,-4});
    if(b==3){A.insert({0,0,0,16});assert(A==V);return 4;}
    if(A==V)return 1;
    Types B=A;
    B.insert({4,0,4,0});B.insert({0,4,0,4});
    if(B==V)return 2;
    A.insert({4,0,0,4});A.insert({0,4,4,0});
    assert(V==A);return 3;
}
void run(const char*prefix,const char*file,const char*mask,const char*dst,const char*flags){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(prefix);auto O=basefour::orders(5,0);
    ifstream f(file,ios::binary),m(mask,ios::binary);
    ofstream out(dst,ios::binary),m2(flags,ios::binary);
    assert(f&&m&&out&&m2);
    Restrict R;
    map<tuple<int,int,int>,int>K;
    map<int,four120::Odd> orders;
    Signed a;array<int,5> counts{};int n=0,h=0;
    set<int>P,I;set<Basis>B;
    while(a.read(f)){
       ++n;auto&r=L.at(a.pos-1);auto&p=r.p;
       int bit=m.get();assert(bit>0&&bit<=32);
       if(bit==32){
           assert(p[3]==D/4&&p[4]==D/4&&p[5]==D/4&&(p[6]==D/4||p[6]==3*D/4));
           assert(!p[0]&&!p[1]&&!p[2]&&!p[7]&&!p[10]&&!p[11]);
           for(int i=8;i<=11;i++)assert(a.xy[i]==0);
           auto x=mass(r);int w=bmin(x),b=p[6]/16384;
           assert(w==(b==1?2:3)&&hm(x)==4);
           int e=R.get(r,a,hm(x),w);assert(e>=0);
           auto&t=R.E[e];
           auto[v,add]=K.try_emplace(make_tuple(e,r.id,b),-1);
           if(add)v->second=classify(data(t,O.at(r.id),b),b);
           auto&T=orders.try_emplace(r.id,5,0,O.at(r.id)).first->second;
           auto H=T.H;low120::impose(H,t,0);
           T.add(H,a.restore(r));assert(T.ok(H));
           for(int i:{5,6,7}){
              auto N=H;
              int d=i==5?10:i==6?6:30;
              T.eq(N,{},d*next120::radical_form(i),{},i==7?16*b:16);
              assert(!T.ok(N));
           }
           int k=v->second;counts[k]++;
           if(k==0)continue;
       }else{
           continue;
       }
       a.write(out);m2.put(bit);++h;
       P.insert(a.pos);I.insert(r.id);B.insert(r.E);
    }
    assert(n==13724&&f.eof()&&m.get()==-1);
    out.close();m2.close();assert(out&&m2);
    cout<<"Primitive types";for(int t:counts)cout<<" "<<t;cout<<endl;
    cout<<"End "<<h<<" "<<P.size()<<" "<<I.size()<<" "<<B.size()<<endl;
}
}
#ifndef OCTMULTIFOURMESH_INCLUDE
int main(int n,char**v){
    assert(n==6);
    fourmesh120::run(v[1],v[2],v[3],v[4],v[5]);
}
#endif
