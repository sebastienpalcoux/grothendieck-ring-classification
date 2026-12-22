// The conductor-eight column and the common support at 24 and 120.
// Compile with assertions as in octmultilow.cc.
#define OCTMULTILOW_INCLUDE
#include "octmultilow.cc"
namespace wave120 {
using namespace low120;
using namespace six120;
using Profile=array<int,5>;
struct Colour{
    int signature=-1,code=-1;
};
map<F,Colour> cache;
Colour colour(F z){
    z=normal(z,16);
    auto [it,fresh]=cache.try_emplace(z);
    if(fresh){
       auto& c=six120::C;
       for(int t:c.coarse[pack3(z)]){
           auto& b=c.masks[t];
           auto w=normal(mul(z,b.inv,16),16);
           auto h=c.H.find(pack4(w));if(h==c.H.end())continue;
           assert(h->second.size()==1&&it->second.signature==-1);
           int s=8;
           for(int k=0;k<8;k++){
               bool ok=true;
               for(int g=0;g<8;g++)
                   if((((b.sig>>g)^b.sig)&1)!=(sign(k,g)<0))ok=false;
               if(ok)s=k;
           }
           bool ind=s==0;
           if(!c.good(z,2,ind))continue;
           auto a=h->second.front().first;
           F u=mododd(prod(prod(a,b.a),powodd(rho,6,3)),3);
           int code=10000;
           for(int g=0;g<8;g++){
               int m=0;
               for(int x:normalodd(act(g,u),3))m=3*m+x;
               code=min(code,m);
           }
           it->second={s,2*code+(t&1)};
       }
    }
    return it->second;
}
int contact(Basis w,int support=254){
    for(auto& v:w)v=2*v;
    set<int> beta;
    Slice B(strip(kernel(w,255),2),2);
    B.each([&](F z){
       auto r=colour(z);
       if(!r.signature)beta.insert(r.code);
       return false;
    });
    int mask=0;
    Slice A(strip(kernel(w,support),2),2);
    A.each([&](F z){
       auto r=colour(z);
       if(r.signature>0&&beta.count(r.code))mask|=1<<r.signature;
       return false;
    });
    return mask;
}
// For an orbit shorter than eight, restrict to binary modes 3,4,7.
struct Small:Visitor{
    map<Basis,int> seen;
    ll tried=0;
    void visit(const Assignment& s)override{
        ++tried;
        auto [it,fresh]=seen.try_emplace(s.E,-1);
        if(fresh)it->second=contact(s.E,152);
        assert(it->second==0);
    }
};
void check(istream&in){
    LowRecord r;
    map<Basis,pair<int,int>> masks;
    map<Profile,array<ll,5>> cnt;
    map<int,vector<LowRecord>> last;
    int n=0;
    while(r.read(in)){
       n++;
       auto& a=r.p;
       if(!r.ny||a[4]!=D/2||a[6]!=D/2)continue;
       bool keep=true;
       for(int i:{0,1,2,3,5})if(a[i])keep=false;
       if(!keep)continue;
       for(int i:{7,11,14,15,16})assert(a[i]==0);
       Profile p{};int l=0;
       for(int i:{12,13,10,8,9}){
           assert(a[i]%(D/16)==0);
           p[l++]=a[i]/(D/16);
       }
       auto [it,fresh]=masks.try_emplace(r.E);
       auto&[full,restricted]=it->second;
       if(fresh){
           full=contact(r.E);
           if(full)restricted=contact(r.E,152);
       }
       assert((full==0||full==16)&&(restricted==0||restricted==16));
       auto& c=cnt[p];c[0]++;c[1]+=r.ny;
       if(full)c[2]++;
       c[3]|=full;
       if(restricted){
           c[4]++;
           assert((p==Profile{8,0,0,-6,12}||p==Profile{8,0,0,-6,16}));
           if(p[4]==16)last[r.id].push_back(r);
       }
    }
    assert(in.eof());
    cout<<"Projections "<<n<<" lattices "<<masks.size()<<endl;
    for(auto& [p,c]:cnt){
       cout<<"Profile";
       for(int k:p)cout<<" "<<k;
       for(ll k:c)cout<<" "<<k;
       cout<<endl;
    }
    auto O=basefour::orders(5,2);
    Counts c{};Bounds32 cost;addweights(cost);Small test;
    for(auto&[id,z]:last)replay(2,O[id],z,cost,c,test);
    cout<<"Small "<<last.size();
    for(int i=8;i<16;i++)cout<<" "<<c[i];
    cout<<" "<<test.tried<<endl;
}
void run(int n,char**c){
    low120::init();
    if(n==2){
        ifstream data(c[1]);assert(data);
        check(data);
    }else{
        assert(n==1);
        stringstream data;
        low120::project(2,&data);
        check(data);
    }
}
}
#ifndef OCTMULTIWAVE_INCLUDE
int main(int n,char**c){wave120::run(n,c);}
#endif
