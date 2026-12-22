// At most two companions to conductor eight. C++17 with assertions.
// Input records of octmultisection and octmultilift. The output has
// the same binary format as the latter and the same projection numbers.
#define OCTMULTILIFT_INCLUDE
#include "octmultilift.cc"
namespace fork120{
using namespace section120;
using lift120::Signed;
const int mode[4]={2,3,6,7};

// Divide alpha by 2^a and rho^r, 0<=r<4. Use precision eight.
void universal(){
    auto& C=six120::C;
    set<F> units;
    for(auto&[k,w]:C.H){
       F z;
       for(int i=0;i<8;i++)z[i]=int(k>>(4*i))&7;
       units.insert(normal(z,8));
    }
    assert(units.size()==512);
    assert(res(half(prod(prod(rho,rho),prod(rho,rho))))==1);
    int counts[4]{};
    for(int r=0;r<4;r++){
       F t=power(rho,r,8),R[8];
       for(int h=1;h<8;h++)
          R[h]=power(residue(half(prod(act(h,rho),invrho)),4),r,4);
       for(int m=0;m<512;m+=2){
          auto& M=C.masks[m];
          int sg=M.sig^((r&1)?C.sigpi:0);
          if(sg==0||sg==255)continue;
          F B=power(residue(M.inv,8),47,8);
          for(auto&u:units){
             F z=times2(u,B,8);
             assert(res(z)==1);
             F q=times2(t,z,8);
             if(tr(q)%8)continue;
             F iz=power(residue(z,4),23,4),d[8]{};
             bool ok=true;
             for(int h=1;h<8&&ok;h++){
                d[h]=times2(times2(act(h,z),iz,4),R[h],4)-sign(h,4)*::one;
                if(tr(d[h])%4)ok=false;
                for(int k=1;k<=h;k++)
                   if(tr(times2(d[h],d[k],8))%(k==h?8:4))ok=false;
             }
             if(ok){
                assert(!(r%2)&&!(radical(q)[4]%4));
                counts[r]++;
             }
          }
       }
    }
    cout<<"Fork residues";
    for(int x:counts)cout<<" "<<x;
    cout<<endl;
}

struct Values{
    using Row=array<F,8>;
    vector<Row> reps;
    Basis W;
    bool valid=false,exact=true;
    int regular=-1;
    explicit Values(const Basis&E):W(doubled(E)){
       if(Check(E).allowed!=200)return;
       induction(W).each([&](F z){
          if(!six120::C.good(z,0,true))return false;
          z=residue(z,16);
          if(gcd(radical(z)[4],16)!=8)exact=false;
          F iz=power(z,95,16);
          Row f{};
          for(int h=1;h<8;h++){
             f[h]=times2(iz,act(h,z),16)-sign(4,h)*::one;
             assert(residue(f[h],4)==F{});
             assert(tr(f[h])%4==0);
             for(int k=1;k<=h;k++)
                assert(tr(times2(f[k],f[h],8))%(k==h?8:4)==0);
          }
          reps.push_back(f);return false;
       });
       valid=true;
    }
    // Compare on all h agreeing on the characters of the oriented pair.
    bool pair(const F&b,int a)const{
       for(auto&f:reps){
           int mask=255;
           for(int h=1;h<8;h++){
              F t=16*f[h];
              for(int i=0;i<4;i++)if(b[i]){
                 int d=b[i],k=mode[i]^2;
                 t=t+4*d*(f[h]+sign(k,a)*act(a,f[h]));
                 for(int g=0;g<8;g++)t=t-d*sign(k,g)*act(g,f[h]);
              }
              t=residue(t-16*(sign(2,h)-sign(4,h))*::one,64);
              if(t!=F{})for(int k=0;k<8;k++)if(sign(k^2,h)>0)mask&=~(1<<k);
           }
           if(mask&~16)return true;
       }
       return false;
    }
    bool possible(){
        if(regular>=0)return regular;
        if(!exact)return regular=1;
        auto L=kernel(W,254);
        for(int n=0;n<=6;n++){
           if(n&&n%2==0){
              F f=power(rho,n,16);
              if(Slice(L,n).each([&](F z){
                  z=residue(z,16);
                  if(gcd(radical(times2(f,z,16))[4],16)!=8)return false;
                  if(!six120::C.good(z,n,false))return false;
                  auto p=profile(z,n,false);assert(p);
                  return leading2(p->first,p->second);
              }))return regular=1;
           }
           cut(L);
        }
        return regular=0;
    }
};
struct Pass{
    map<Basis,Values> lists;
    map<pair<int,Basis>,System> rows;
    map<tuple<int,Basis,F>,int> tested;
    vector<Basis> orders;
    explicit Pass(vector<Basis> A):orders(move(A)){}
    int parity(const LowRecord&r){
        auto p=r.p;
        F key={p[3],p[10],p[11],0,p[9]==D,
               ll(D)*((D+p[9])/2+p[8])==2LL*p[8]*p[8]};
        for(int k:{3,4,5,6,12,13})if(p[k])key[3]|=1<<k;
        auto[t,add]=tested.try_emplace(make_tuple(r.id,r.E,key),0);
        if(!add)return t->second;
        auto[b,fresh]=rows.try_emplace(make_pair(r.id,r.E));
        if(fresh)b->second.parity(orders.at(r.id),r.E);
        System z=b->second;
        z.known(p);
        return t->second=z.test();
    }
    // Zero means retain. The remaining codes distinguish the two tests.
    int remove(const LowRecord&r){
       auto p=r.p;
       if(p[3]!=D/2||p[0]||p[1]||p[2])return 0;
       F b{};
       for(int i=0;i<4;i++){
           if(p[3+i]%(D/4))return 0;
           b[i]=p[3+i]/(D/4);
       }
       int a=0;
       for(int g:{1,4,5}){
          bool ok=true;
          for(int i=1;i<4;i++)if(b[i]&&sign(mode[i],g)>0)ok=false;
          if(ok)a=g;
       }
       if(!a)return 0;
       auto& v=lists.try_emplace(r.E,r.E).first->second;
       if(!v.valid)return 0;
       int h=parity(r);
       if(!h)return 0;
       if(v.pair(b,a))return 0;
       if(h==2)return 1;
       if(!v.possible())return 2;
       return 0;
    }
};

void run(const char*projection,const char*signed_file,const char*destination){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    Pass trial(basefour::orders(5,0));
    universal();
    auto R=lift120::records(projection);
    vector<int> used(R.size()+1,-1);
    map<int,array<int,3>> count;
    set<int> U,I;
    set<Basis> E;
    int n=0,keep=0;
    ifstream file(signed_file,ios::binary);assert(file);
    ofstream dst(destination,ios::binary);assert(dst);
    Signed v;
    while(v.read(file)){
       auto&r=R.at(v.pos-1);
       auto&p=r.p;int h=0;
       for(int i=0;i<4;i++)if(p[3+i])h|=1<<i;
       if(h==1)continue;
       n++;
       int&k=used[v.pos];if(k<0)k=trial.remove(r);
       count[h][k]++;
       if(k)continue;
       v.write(dst);keep++;
       U.insert(v.pos);I.insert(r.id);E.insert(r.E);
    }
    dst.close();
    assert(file.eof()&&dst&&n==4870463);
    for(auto&[h,c]:count){
       cout<<"Fork "<<h;
       for(int x:c)cout<<" "<<x;
       cout<<endl;
    }
    cout<<"Fork left "<<U.size()<<" "<<I.size()<<" "<<E.size()<<" "<<keep<<endl;
}
}
#ifndef OCTMULTIFORK_INCLUDE
int main(int argc,char**argv){
   assert(argc==4);
   fork120::run(argv[1],argv[2],argv[3]);
}
#endif
