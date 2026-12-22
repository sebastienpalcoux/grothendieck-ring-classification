// Indicators and signatures on the common supports at valuation seven.
// C++17 with assertions. Use projections of octmultisplit and the signed
// lifts and two-byte shape masks of octmultitag.
#define OCTMULTITAG_INCLUDE
#include "octmultitag.cc"
namespace weights120 {
using namespace tag120;
using tag120::Join;
using tag120::Shape;

// Test the row of a label of negative indicator after division by two.
bool positive(const Basis&O,const LowRecord&r,int l){
    System B;B.parity(O,Basis{});B.known(r.p);
    System::Row u{};u[16]=1;u[14+indexof(l)]=U(-1);B.T.add(u);
    return B.divisible(64);
}

bool admissible(int l,array<int,3> s){
    for(int k:{2,l}){
        bool a=(s[0]&7)==k,b=(s[1]&7)==k;
        if(s[2]<0){
            if(a!=b)return false;
        }else{
            bool c=(s[2]&7)==k;
            if(a!=b||(c&&!a))return false;
        }
    }
    return true;
}
bool repeated(Join&J,const Shape&t,int sig){
    if(t.size()!=2||t[0]!=t[1])return false;
    const auto&A=J.entries(t[0],64);
    for(auto&v:J.targets)for(auto&[a,X]:A){
        auto z=v.subtract(a,64);
        if(!(z<a)&&!(a<z)&&X.count(sig))return true;
    }
    return false;
}
void run(const char*catalog_file,const char*src,const char*shapes_file,const char*dst){
    low120::init();second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(catalog_file);auto O=basefour::orders(5,0);
    ifstream f(src,ios::binary),g(shapes_file,ios::binary);
    assert(f&&g);
    Signed a;int n=0,total=0,yes=0,unknown=0;
    map<int,int> bits,weights;
    while(a.read(f)){
        int b=g.get(),c=g.get();assert(b>=0&&c>=0);
        ++n;int m=b+(c<<8);
        if(m){
            bits[a.pos]|=m;
            weights[a.pos]++;
            total++;
        }
    }
    assert(n==1736225&&f.eof()&&g.get()<0&&g.eof());
    ofstream out(dst);assert(out);
    map<pair<Basis,int>,Join> M;
    map<tuple<Basis,int,int,int>,bool> rep;
    int lines=0;
    for(auto&[pos,v]:bits){
       auto&r=L.at(pos-1);int h=pairmask(r),l=labels(h).second;
       auto&J=M.try_emplace(make_pair(r.E,h),r.E,h).first->second;
       bool good=positive(O.at(r.id),r,l);
       if(good)yes+=weights[pos];else unknown+=weights[pos];
       for(int k=0;k<10;k++)if(v>>k&1){
          auto t=shapes(h).at(k);
          auto&data=J.solve_all(t);assert(!data.empty());
          out<<pos<<" "<<k<<" "<<int(good);
          for(auto s:data){
              for(int u:s)assert(u<0||(u&7));
              if(good&&!admissible(l,s))continue;
              bool same=false;
              if(s[2]<0&&s[0]==s[1]){
                 auto[it,fresh]=rep.try_emplace(make_tuple(r.E,h,k,s[0]));
                 if(fresh)it->second=repeated(J,t,s[0]);
                 same=it->second;
              }
              for(int u:s)out<<" "<<u;
              out<<" "<<int(same);
          }
          out<<"\n";++lines;
       }
    }
    out.close();assert(out);
    cout<<"Weights "<<bits.size()<<" "<<M.size()<<" "<<lines<<" "<<total<<" "<<yes<<" "<<unknown<<endl;
}
}
#ifndef OCTMULTIWEIGHTS_INCLUDE
int main(int argc,char**argv){
   assert(argc==5);
   weights120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
