// Signed lifts of the projections at q=32, j=0.  Assertions required.
// Arguments: the records of octmultisection.cc, a file of signed records.
#define OCTMULTISECTION_INCLUDE
#include "octmultisection.cc"

namespace lift120 {
using namespace low120;

struct Signed {
    int pos=0;
    array<int,12> xy{};
    void set(int number,const Spec&u){
       pos=number;
       for(int k=0;k<12;k++){
          int x=u[k<6? probe::X(k) : Y(k-6)];
          assert(!(x%2048));
          xy[k]=x/2048;
       }
    }
    void write(ostream&out)const{
       assert(pos>0&&pos<65536);
       out.put(char(pos&255));out.put(char(pos>>8));
       for(int x:xy){assert(-32<=x&&x<=32);out.put(char(32+x));}
    }
    bool read(istream&in){
       int l=in.get();
       if(l<0)return false;
       int h=in.get();assert(h>=0);
       pos=l+256*h;
       for(int&x:xy){
           x=in.get()-32;assert(-32<=x&&x<=32);
       }
       return true;
    }
    Spec restore(const LowRecord&r)const{
       auto o=slots();
       Spec a{};a[o[0]]=D;
       for(int i=1;i<18;i++)a[o[i]]=r.p[i-1];
       for(int i=0;i<6;i++){
           a[Ck(i)]=a[A(i)];a[A(i)]=D-a[A(i)]-a[B(i)];
           a[probe::X(i)]=xy[i]*2048;
           a[Y(i)]=xy[i+6]*2048;
       }
       a[Ck(6)]=a[Nk(6)];a[Nk(6)]=D-2*a[t]+a[Nk(6)];
       a[t]=(D-a[t]+a[v])/2;
       return a;
    }
};

// Compressed rows on stable inputs, at output 0 only. The exact powers
// of two divide before taking residues, as in octmultifour.cc.
Z dot(const Mat&u,const Mat&f){
   Z z{};for(int k=0;k<8;k++)z=z+u[k]*f[k];return z;
}
Mat square(const Mat&f){
   Mat v{};for(int k=0;k<8;k++)v[k]=f[k]*f[k];return v;
}
bool stable(Stable&S,const Mat&f){
   auto ff=square(f);
   assert(S.top&&S.known);
   for(int t=4;t>=1;t--){
       for(auto&u:S.P[t].get(S.P[t].st))
           if(!dot(u,f).div(32*D))return false;
       int st=S.P[t].st&S.P[t-1].st;
       auto&a=S.P[t].get(st);auto&b=S.P[t-1].get(st);
       for(int i=0;i<int(a.size());i++){
          auto x=dot(a[i],f),y=dot(b[i],ff);
          if(!x.div(32*D)||!y.div(32*D))return false;
          auto z=x.divide(21);
          if(!(z*z-y.divide(21)).div(2))return false;
       }
   }
   return true;
}
// Difference of two weighted congruences. On a common stable vector
// w we need only F_2(f^4), F_4(f^2), F_8(f) at the vacuum.
bool triple(Stable&S,const Mat&f){
   int st=S.P[3].st&S.P[2].st&S.P[1].st;
   auto&a=S.P[1].get(st);auto&b=S.P[2].get(st);auto&c=S.P[3].get(st);
   auto ff=square(f),ffff=square(ff);
   for(int i=0;i<int(a.size());i++){
       Z x=dot(a[i],ffff),y=dot(b[i],ff),z=dot(c[i],f);
       if((x.a+y.a-y.c-2u*(z.a-z.b))%(128*D))return false;
   }
   return true;
}
int test(Stable&S){
    Mat a{},b{},h[8];
    for(int i=0;i<8;i++){
       a[i]=S.C[i].divide(11);
       b[i]=a[i].inv();
    }
    for(int l=1;l<8;l++){
       for(int i=0;i<8;i++)h[l][i]=a[i^l]*b[i];
       if(!stable(S,h[l]))return 0;
    }
    for(int l=1;l<8;l++)if(!triple(S,h[l]))return 1;
    return 2;
}

struct Filter:low120::Search{
    using low120::Search::Search;
    int pos=0;
    void rec(int k,const Refined&x,ostream*out){
       if(k==23)c[8]++;
       if(k==28){
           c[9]++;
           auto u=lift();Eql H=x.H;L.add(H,u);
           if(!L.ok(H))return;
           c[10]++;
           Stable S(u,j,V);
           int d=test(S);if(!d)return;
           c[11]++;
           if(d==1)return;
           c[12]++;
           if(out){Signed y;y.set(pos,u);y.write(*out);}
           return;
       }
       int n=o[k],i=n-(k<23?probe::X(0):Y(0));
       int h=k<23?D-a[A(i)]-a[B(i)]:a[B(i)];
       int d=x.step(k),p=x.initial(a,k);
       if(p==MM)return;
       for(int z=-h+rem2(p+h,d);z<=h;z+=d){
          a[n]=z;rec(k+1,x,out);
       }
       a[n]=0;
    }
    bool replay(const LowRecord&r,int number,ostream*out){
        pos=number;
        for(int k=1;k<18;k++)a[o[k]]=r.p[k-1];
        assert(good());auto u=lift();Stable S(u,0,V);
        auto R=center.ring(S,m,2);
        int hits=0;auto nx=c[8],ny=c[9],nz=c[12];
        for(auto&x:expand(R))if(x.E==r.E){
           hits++;
           for(int k=0;k<18;k++)
              assert(x.initial(a,k)==rem2(a[o[k]],x.step(k)));
           rec(18,x,out);
        }
        assert(hits==1&&r.nx==c[8]-nx&&r.ny==c[9]-ny);
        return c[12]>nz;
    }
};
vector<LowRecord> records(const char*path){
    vector<LowRecord> r;LowRecord u;
    ifstream f(path);assert(f);
    while(u.read(f))r.push_back(u);
    assert(f.eof()&&r.size()==34735);
    return r;
}
void run(const vector<LowRecord>&r,ostream*out){
   auto O=basefour::orders(5,0);
   Bounds32 cost;addweights(cost);Counts c{};Visitor visitor;
   int nb=0,orders=0;set<Basis> E;
   for(int k=0;k<int(r.size());){
      int id=r[k].id;auto&b=O.at(id);
      Odd L(5,0,b);assert(L.ok(L.H));
      Gram G(32,b,basefour::equations(32,0,b));
      Vac V(32,b,G,3,1<<23);lens::last(V,b,5,true);
      Filter z(0,id,b,V,L,cost,c,visitor,false);
      int n=nb;
      while(k<int(r.size())&&r[k].id==id){
          if(z.replay(r[k],k+1,out)){nb++;E.insert(r[k].E);}
          k++;
      }
      if(nb!=n)orders++;
      if(k<int(r.size()))assert(r[k].id>id);
   }
   if(out)assert(*out);
   cout<<"Signed";
   for(int j=8;j<=12;j++)cout<<" "<<c[j];
   cout<<" / "<<E.size()<<" "<<orders<<" "<<nb<<endl;
}
}
#ifndef OCTMULTILIFT_INCLUDE
int main(int argc,char**argv){
   low120::init();
   if(argc==1){
       second120::normalizer=prod(global120::generators[4],global120::generators[4]);
       using namespace lift120;
       run(section120::filter(edge120::filter(sparse120::filter(
                    0,light120::filter(light120::make_rows(0))))),nullptr);
   }else{
       assert(argc==3);ofstream out(argv[2],ios::binary);assert(out);
       lift120::run(lift120::records(argv[1]),&out);
   }
}
#endif
