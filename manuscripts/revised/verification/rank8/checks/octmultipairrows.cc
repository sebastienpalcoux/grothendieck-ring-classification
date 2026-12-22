// Further pairs with a regular orbit, at valuation seven.
// C++17. Supply projection file, signed lifts and flags of octmultipairorbit,
// then the paths for surviving lifts and their flags.
#define OCTMULTIPAIRORBIT_INCLUDE
#include "octmultipairorbit.cc"
namespace pairrow120 {
using namespace pairorbit120;
using mirror120::Profile;
using mirror120::Weight;
using mirror120::Value;
using mirror120::bits;
using four120::Z;
using four120::Mat;
using four120::Pair;
using ll=long long;
template<class Func>void each(const Box&b,int n,int k,Func fn){
   auto R=kernel(b.W,254);for(int i=0;i<4*n;i++)cut(R);
   Lattice L(16);
   auto d=power(residue(half(power(rho,4,32)),16),n,16);
   for(auto r:R)L.add(times2(r,d,16));
   for(auto xy:b.target){
     auto it=b.u.bank.find({b.h,n,xy[0],xy[1]});if(it==b.u.bank.end())continue;
     for(int s:it->second){
       auto&c=b.u.items[s];
       if(!b.m&&((b.i==2&&!c.lead)||((b.i==3||b.j==3)&&(c.m&2))))continue;
       if(c.sign==k&&L.contains(c.z))fn(c);
     }
   }
}
bool compatible(const Profile&p,const array<Value,4>&rows){
   static const Weight W;
   vector<array<int,4>> allowed;
   for(auto&s:W.r){
      bool ok=true;
      for(int g=0;g<35;g++){
         U a=0;
         for(int j=0;j<4;j++)a+=(rows[j][g]*U(s[j]))&bits;
         if((a&bits)!=((p.aim[g]+4*p.t.v[g])&bits)){ok=false;break;}
      }
      if(ok)allowed.push_back(s);
   }
   for(auto&a:allowed)for(auto&b:allowed)if(a[1]==b[0])
   for(auto&c:allowed)if(a[2]==c[0]&&b[2]==c[1])
   for(auto&d:allowed)if(a[3]==d[0]&&b[3]==d[1]&&c[3]==d[2])
      return true;
   return false;
}
struct Mat3{
   ll xx,zz,uu,xz,xu,zu;
   void sub(int s,int x,int z,int u){
       xx-=s*x*x;zz-=s*z*z;uu-=s*u*u;
       xz-=s*x*z;xu-=s*x*u;zu-=s*z*u;
   }
   bool psd()const{
       if(min({xx,zz,uu})<0)return false;
       if(xx*zz<xz*xz||xx*uu<xu*xu||zz*uu<zu*zu)return false;
       return xx*zz*uu+2*xz*xu*zu>=xx*zu*zu+zz*xu*xu+uu*xz*xz;
   }
};
struct Gram{
    Mat3 d[7];
    Gram(const LowRecord&r,const Signed&a){
       constexpr int k[]={12,13,3,5,4,6};
       for(int h=0;h<6;h++){
          ll B=r.p[k[h]]/2048,A=32-B,X=a.xy[h],Y=a.xy[h+6];
          d[h]={8*(32*A-X*X),32*(32*B-Y*Y),128*A*B,-16*X*Y,32*B*X,-64*A*Y};
       }
       ll v=r.p[9]/2048,t=(32+v)/2,x=r.p[8]/2048;
       d[6]={4*32*(t+x)-8*x*x,8*(1024-v*v),0,8*x*(32-v),0,0};
    }
    bool test(int i,int x,int z,int u)const{
       auto a=d[i];a.sub(8,x,z,u);return a.psd();
    }
};
struct Adj{
   Mat C,B,D;
   int n;
   Z r[4][8];
   Adj(F x,F z,int n):C(local_row(x)),B(local_row(z)),n(n){
      for(int g=0;g<8;g++){
        D[g]=Pair::shrink(C[g],n).inv();
        B[g]=Pair::shrink(B[g],n);
        C[g]=Pair::shrink(C[g],n);
      }
      for(int g=0;g<4;g++){
         for(int l=0;l<8;l++){
            r[g][l]=D[g]*C[l^g];
         }
      }
   }
   // Compare the two moments and three products for each Gamma.
   int testGamma(const Adj&I)const{
     for(int h=0;h<8;h++){
       Z y{},z{},a[3]{};
       for(int g=0;g<4;g++){
         Z m=(D[g]*D[g].bar())*(B[h^g]*B[g].bar());
         Z p=(I.D[g]*I.D[g].bar())*(I.B[h^g]*I.B[g].bar());
         y=y+m+p*U(g?1:9);z=z+m*m+p*p*U(g?1:-7);
         for(int s=0;s<3;s++)a[s]=a[s]+m*r[g][1<<s]+p*I.r[g][1<<s]*U(g?1:9);
       }
       if(!y.div(16)||!z.div(32))return 0;
       for(auto b:a)if(!b.div(16))return 1;
     }
     return 2;
   }
};
struct Grid:RowSearch{
    struct Point{F x;int n,g;};
    Grid(const System&B):RowSearch(B,3,7,8){}
    map<Profile,vector<Point>>bank;
    template<class T>void build(const T&P){
       map<mirror120::Key,set<Profile>> tab;
       for(auto&[p,_]:P)tab[p.t].insert(p);
       run([&](F X,const Mat&c,int n){
          if(n!=0&&n!=4)return;
          mirror120::Key k{};k.x=4*X[4];k.y=4*X[5];
          Block b;b.set(c,8,3,7,n);k.v=b.sum;
          auto it=tab.find(k);if(it==tab.end())return;
          F xx{};for(int g=0;g<7;g++)xx[g]=4*X[g]*X[g];
          for(auto&p:it->second)if(p.ok(xx)&&compatible(p,b.row))
              bank[p].push_back({X,n,n?12:2});
       });
    }
    // RowSearch puts z at 0..6, the six u entries other than the
    // first active entry at 7..12, then x in reverse order and 64.
    int v[21]{};
    Gram *G=nullptr;
    template<class Fn>void one(int a,Fn&fn){
       U q=0;for(int j=a+1;j<21;j++)q-=rows.A[a][j]*U(v[j]);
       q&=m-1;U d=rows.A[a][a];if(q%d)return;
       int step=m/d,e=q/d;
       int b=a==6?32:64;
       for(v[a]=e-(e+b)/step*step;v[a]<=b;v[a]+=step){
          if(a==6&&!G->test(a,v[19-a],v[a],0))continue;
          if(a<=1&&!G->test(a,v[19-a],v[a],v[a+7]))continue;
          if(a>6||a==1)one(a-1,fn);
          else if(a==6){
             bool ok=true;
             for(int i=5;i>=2;i--){
                U c=0;for(int j=i;j<21;j++)c+=rows.A[i][j]*U(v[j]);
                if(c%m)ok=false;
             }
             if(ok)one(1,fn);
          }else{
             F z{},u{};for(int i=0;i<7;i++)z[i]=v[i];
             u[0]=v[7];u[1]=v[8];u[4]=u[5]=64;
             fn(z,u);
          }
       }
    }
    template<class Fn>void rowsAt(const Signed&a,Gram&g,F X,Fn fn){
       G=&g;
       v[4]=-2*a.xy[10];v[5]=-2*a.xy[11];
       for(int i=0;i<7;i++)v[19-i]=X[i];
       assert(X[7]==0);
       v[20]=v[11]=64;
       one(8,fn);
    }
};
struct Classes{
   Box b;
   int numbers[4]={0,-1,-1,-1};
   Classes(const Universe&u,const Basis&E,int h):b(u,E,h){}
   int at(int f){
      assert(f>=1&&f<=3);
      int& a=numbers[f];
      if(a>=0)return a;
      each(b,f>1,b.h==3?5:f==3?2:1,[&](auto&v){
        assert(a<0||a==v.m);a=v.m;
      });
      assert(a>=0);
      return a;
   }
};
int angle(const LowRecord&r,const Signed&a,Classes&C,int f){
   auto&p=r.p;
   if(C.b.h==3){
      assert(f==2&&C.b.m==107&&C.at(1)==104);
      int t=0;
      if(p[8]==-10*2048&&(p[9]==24*2048||p[9]==28*2048))t++;
      if(p[8]==-14*2048&&p[9]==28*2048)t++;
      assert(t&&p[10]==0&&p[11]==-16*2048&&p[12]==0&&p[13]==8*2048);
      return 0;
   }
   assert(C.b.h==10&&!C.b.m);
   for(int t=1;t<=3;t++)if(f&(1<<t)){
      int m=C.at(t);
      assert(t==1?m==1:t==2?(m==256||m==365):m==273);
      assert(p[10]==0&&!p[11]);
      if(!(m&1))continue;
      int z=abs(a.xy[4]+a.xy[10]);
      if(z==32||(z>=16&&(p[9]==28*2048||p[8]>=-10*2048)))f^=1<<t;
      assert(p[8]>=-14*2048&&p[9]<=32*2048);
   }
   return f;
}
struct Record{int f=0,rows=0,adj=0;};
void run(const char*src,const char*lifts,const char*shapes,const char*dst,const char*masks){
   low120::init();
   second120::normalizer=prod(global120::generators[4],global120::generators[4]);
   Universe U;
   auto L=catalog(src);
   auto O=basefour::orders(5,0);
   ifstream f(lifts,ios::binary),g(shapes,ios::binary);
   assert(f&&g);
   map<pair<Basis,int>,Classes> M;
   vector<Signed>A;vector<Record> R;
   map<int,map<Profile,vector<int>>> T;
   Signed a;
   array<int,12> counts{};int initial=0;
   while(a.read(f)){
      int k=g.get();assert(k>0&&k<48&&!(k&16));int old=k&14;
      auto&r=L.at(a.pos-1);int h=pairmask(r);
      if(old){
          initial++;
          auto&C=M.try_emplace({r.E,h},U,r.E,h).first->second;
          int z=angle(r,a,C,old);
          if(z)T[a.pos][Profile(r,3,7,column(r,a))].push_back(int(A.size()));
          k^=old^z;
          for(int i=1;i<=3;i++){
             if(old>>i&1)++counts[i-1];
             if(z>>i&1)++counts[i+2];
          }
      }
      A.push_back(a);R.push_back({k,0,0});
   }
   assert(f.eof()&&g.get()==-1&&A.size()==263142);
   cout<<"Types "<<initial<<" "<<M.size()<<" "<<T.size()<<endl;
   for(auto&[p,P]:T){
      auto&r=L.at(p-1);
      System B;B.parity(O.at(r.id),r.E);B.known(r.p);
      Grid C(B);C.build(P);
      for(auto&[v,I]:P)for(int i:I){
          auto&a=A[i];auto&k=R[i];
          Gram G(r,a);
          F y{};y[7]=32;y[6]=r.p[9]/2048;
          for(int j=0;j<6;j++)y[j]=2*a.xy[j+6];
          Adj H(column(r,a),y,0);
          for(auto&w:C.bank[v])if(w.g&k.f&~k.adj){
            C.rowsAt(a,G,w.x,[&](F z,F u){
                int q=w.g&k.f;
                if(abs(u[0])==64)q&=8;
                k.rows|=q;
                if(!(q&~k.adj))return;
                Adj J(w.x,z,w.n);
                if(J.testGamma(H)==2)k.adj|=q;
            });
          }
      }
   }
   ofstream out(dst,ios::binary),flags(masks,ios::binary);assert(out&&flags);
   set<int> pos,ids;set<Basis> orders;
   int total=0,reg=0;
   for(int i=0;i<int(A.size());i++){
      auto&a=A[i];auto&k=R[i];
      for(int j=1;j<=3;j++){
         if(k.rows>>j&1)++counts[5+j];
         if(k.adj>>j&1)++counts[8+j];
      }
      int b=(k.f&33)|k.adj;if(!b)continue;
      if(k.adj)++reg;
      auto&r=L.at(a.pos-1);ids.insert(r.id);pos.insert(a.pos);orders.insert(r.E);
      a.write(out);flags.put(char(b));++total;
   }
   cout<<"Steps";for(int i:counts)cout<<" "<<i;cout<<endl;
   cout<<"Rows "<<reg<<" "<<pos.size()<<" "<<ids.size()<<" "<<orders.size()<<" "<<total<<endl;
   out.close();flags.close();assert(out&&flags);
}
}
#ifndef OCTMULTIPAIRROWS_INCLUDE
int main(int argc,char**argv){
   assert(argc==6);
   pairrow120::run(argv[1],argv[2],argv[3],argv[4],argv[5]);
}
#endif
