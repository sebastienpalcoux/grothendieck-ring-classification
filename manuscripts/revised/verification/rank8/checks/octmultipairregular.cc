// The last regular groups in the three further pairs at valuation seven.
// Input: projection file, signed stream and flags of octmultipairsmall.
// Output: signed stream at denominator eight.
#define OCTMULTIPAIRROWS_INCLUDE
#include "octmultipairrows.cc"
namespace pairregular120 {
using namespace pairrow120;
using mirror120::Profile;

// Residues of the normalized alpha/2 at n=4.
struct Test{
  set<F> d;
  Test(const Box&b,int k){
    each(b,1,k,[&](auto&r){d.insert(residue(r.z,4));});
  }
  bool possible(const Mat&c)const{
    F u[4];
    for(int g=0;g<4;g++)u[g]=residue(four120::Space::cv(c[g].divide(1).inv()),4);
    for(auto&a:d){
       F x=times2(a,u[0],4);bool ok=true;
       for(int g=1;g<4;g++)if(times2(act(g,a),u[g],4)!=x)ok=false;
       if(ok)return true;
    }
    return false;
  }
};

// The fourth-rotation coordinate at conductor twelve is integral
// after removal of the scale 64.
void zero(const System&base,const LowRecord&r){
  const F h={-14,28,0,0,16,0};
  for(int t=0;t<6;t++)assert(r.p[8+t]==2048*h[t]);
  auto T=base.T;
  System::Row s{};s[18]=1;s[19]=U(-1);T.add(s);
  s={};s[18]=System::m/64;T.add(s);
  s={};s[14]=System::m/64;
  assert(!T.add(s));
}

void run(char**argv){
  low120::init();
  second120::normalizer=prod(global120::generators[4],global120::generators[4]);
  auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
  ifstream f(argv[2],ios::binary),g(argv[3],ios::binary);assert(f&&g);
  ofstream out(argv[4],ios::binary);assert(out);
  Universe universe;
  map<int,map<Profile,int>> projections;
  map<pair<int,Profile>,array<int,4>> weights;
  set<int> positions,ids;set<Basis> lattices;
  Signed a;int total=0,left=0,regular=0;
  while(a.read(f)){
    int flag=g.get();assert(flag>0&&!(flag&~46));++total;
    auto&r=L.at(a.pos-1);
    if(flag&32){
       a.write(out);positions.insert(a.pos);ids.insert(r.id);lattices.insert(r.E);++left;
    }
    int k=flag&14;
    if(!k)continue;
    assert(pairmask(r)==10);++regular;
    Profile p(r,3,7,column(r,a));
    projections[a.pos][p]|=k;
    auto&v=weights[{a.pos,p}];
    for(int i=1;i<=3;i++)if(k>>i&1)v[i]++;
  }
  assert(total==152679&&f.eof()&&g.get()==-1&&regular==7337);
  out.close();assert(out);
  array<int,4> initial{},after{};
  map<Basis,pair<Test,Test>> checks;
  for(auto&[p,A]:projections){
     auto&r=L.at(p-1);
     System u;u.parity(O.at(r.id),r.E);u.known(r.p);
     Grid M(u);M.build(A);
     for(auto&[profile,t]:A){
        auto&w=weights.at({p,profile});
        for(int b=1;b<=3;b++)initial[b]+=w[b];
        if(t&2)zero(u,r);
        if(!(t&12))continue;
        auto it=checks.find(r.E);
        if(it==checks.end()){
           Box Q(universe,r.E,10);
           it=checks.try_emplace(r.E,Test(Q,1),Test(Q,2)).first;
        }
        bool seen=false;
        for(auto&z:M.bank.at(profile))if(z.n==4){
           auto q=local_row(z.x);
           for(int h=1;h<4;h++)assert((q[h]-q[0]).div(4));
           if((z.x[4]+z.x[5])%32)continue;
           seen=true;
           if(t&4)assert(!it->second.first.possible(q));
           if(t&8)assert(!it->second.second.possible(q));
        }
        if(seen)for(int j=2;j<=3;j++)after[j]+=w[j];
     }
  }
  cout<<"Regular "<<projections.size()<<" "<<checks.size()<<" "<<initial[1]<<" "
      <<initial[2]<<" "<<initial[3]<<" "<<after[2]<<" "<<after[3]<<endl;
  cout<<"Eight "<<left<<" "<<positions.size()<<" "<<ids.size()<<" "<<lattices.size()<<endl;
}
}
int main(int n,char**v){assert(n==5);pairregular120::run(v);}
