// Local compressions of the three regular orbits.
// C++17 with assertions. Arguments: projection list, frame records,
// masks from quarterequal and output masks.
#define OCTMULTIQUARTEREQUAL_INCLUDE
#include "octmultiquarterequal.cc"
namespace quartergram120{
using namespace quarterequal120;
using quarterequal120::Datum;
using quarterequal120::Traits;
using quarterequal120::Source;
using quartermatch120::eps;

using K4=array<int,4>;
using HX=array<K4,3>;
// h indexed by g=0,1,4,5. Frequencies indexed by k=0,...,3
// corresponding to binary characters 2,6,3,7.
struct Mix19{
    using Pair=array<int,2>;
    static bool pos(int a,int b,int c,int u,int v,int w){
        return min({a,b,c,a*b-u*u,a*c-v*v,b*c-w*w,
                 a*b*c+2*u*v*w-a*w*w-b*v*v-c*u*u})>=0;
    }
    int table[5][5][5][5]{};
    Mix19(){
        for(int x=-2;x<=2;x++)for(int b=-2;b<=2;b++)for(int c=-2;c<=2;c++)
        for(int e=-2;e<=2;e++)for(int p=-2;p<=2;p++)for(int q=-2;q<=2;q++)for(int r=-2;r<=2;r++){
            bool ok=true;
            for(int s:{4,-4})if(!pos(6+s*x,4+e+s*p,4+e+s*r,
                       2+s*b,2+s*c,-e+s*q))ok=false;
            if(ok)table[x+2][b+2][c+2][e+2]|=1<<((p&1)+2*(q&1)+4*(r&1));
        }
    }
    bool gram(int k,const HX&A,int e)const{
        return possible(k,A,e);
    }
    int possible(int k,const HX&A,int e)const{
        int x=A[0][k],b=A[1][k],c=A[2][k];
        assert(abs(x)<=2&&abs(b)<=2&&abs(c)<=2);
        return table[x+2][b+2][c+2][e+2];
    }
    static K4 transform(K4 h){
        K4 e{};
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)
             e[i]+=h[j]*sign(label[i+2],eps(j));
        return e;
    }
    map<HX,vector<K4>>cache;
    const vector<K4>& angular(const HX&A){
       auto[it,n]=cache.try_emplace(A);auto&L=it->second;if(!n)return L;
       for(int p=-1;p<=1;p++)for(int q=-2;q<=2;q++)for(int r=-2;r<=2;r++)for(int s=-2;s<=2;s++){
           K4 h{p,q,r,s};if(p*p+q*q+r*r+s*s>4)continue;
           auto e=transform(h);bool ok=true;for(int k:e)if(abs(k)>2)ok=false;
           if(!ok)continue;
           if(!(possible(0,A,e[0])&possible(1,A,e[1])))continue;
           if(!(possible(2,A,e[2])&possible(3,A,e[3])))continue;
           L.push_back(h);
       }
       return L;
    }
    static K4 xrow(const F&x){
        K4 q{};
        for(int i=0;i<4;i++){assert(x[2+i]%16==0);q[i]=x[2+i]/16;}
        return q;
    }
    static HX profile(const Traits&t,const Datum&b,const Datum&c){
         return {xrow(t.X),xrow(b.x),xrow(c.x)};
    }
};
struct L19{
    using MA=array<array<int,14>,4>;
    struct Shell{
       MA x{},y{};
       void fill(int i,const Mat&C,int g){
           auto v=C[g].inv();
           for(int h=1;h<8;h++){
             auto b=v*C[g^h]-Z{U(sign(h,4))};
             int j=2*(h-1);
             x[i][j]=(b.a/2)&7;x[i][j+1]=(b.c/2)&7;
             y[i][j]=(b.b/2)&7;y[i][j+1]=(b.d/2)&7;
           }
       }
       static bool perm(const MA&m,int i,int a,int b,int c){
           for(int j=0;j<14;j++)
              if((i*m[0][j]+a*m[1][j]+b*m[2][j]+c*m[3][j])&7)return false;
           return true;
       }
       bool pass(int j,int h)const{
           int z=!j;
           if(!perm(x,2*z,2*z,-2*z,-2*z)||!perm(x,2*z,-2*z,h,-h)
                          ||!perm(x,2*z,-2*z,-h,h))return false;
           if(h%2==0&&perm(y,4*z,0,0,0))return true;
           int r=28-4*z-2*h*h;
           for(int a=-4;a<=4;a+=2)for(int b=(h&1)-4;b<=5;b+=2)
             for(int c=(h&1)-4;c<=5;c+=2)
               if(a*a+b*b+c*c<=r&&perm(y,4*z,a,b,c))return true;
           return false;
       }
    };
    Mat R[4];
    int seen[4][5]{};
    L19(const Traits&t,const Datum&a,const Datum&b,const Datum&c){
       R[0]=t.C;int i=1;
       for(auto v:{&a,&b,&c}){
          R[i]=local_row(v->x);for(auto&x:R[i])x=x.divide(v->n/4);
          i++;
       }
    }
    Shell q[4];bool fresh[4]{};
    bool test(K4 h){
       for(int j=0;j<4;j++){
          int&v=seen[j][h[j]+2];
          if(!v){
             if(!fresh[j]){
                fresh[j]=true;
                for(int k=0;k<4;k++)q[j].fill(k,R[k],eps(j));
             }
             v=q[j].pass(j,h[j])?1:-1;
          }
          if(v<0)return false;
       }
       return true;
    }
};

// Order of the four types: 2,6,3,7.
struct Scan{
    int bits=0;
    ll total=0;
    const Traits&t;
    Equal E;
    Mix19&J;
    Scan(Par&R,const Traits&t,Mix19&J):t(t),E(R,t),J(J){}
    bool accept(const Datum&a,const Datum&b,const Datum&c){
        const Datum *p=&a,*q=&b,*w=&c;
        if(p->n){if(q->n)swap(p,w);else swap(p,q);}
        if(q->n!=4||w->n!=4||p->n)return false;
        if(!E.good(a,b,c))return false;
        total++;
        bool same=true;
        for(int i=2;i<6;i++)if(q->x[i]!=w->x[i])same=false;
        assert(!same);
        for(int i=2;i<6;i++)assert(t.X[i]==p->x[i]+q->x[i]+w->x[i]);
        if(q->x>w->x)swap(q,w);
        auto d=Mix19::profile(t,*q,*w);
        auto&L=J.angular(d);if(L.empty())return false;
        L19 D(t,*p,*q,*w);
        bool any=false;
        for(auto h:L)if(D.test(h)){
            K4 e=J.transform(h);
            int j=0,k=0,s=0,m=0;
            for(int i=0;i<4;i++){
               if(d[1][i]){
                  assert(!d[0][i]&&abs(d[1][i])==1&&d[1][i]==-d[2][i]);
                  assert(e[i]==2||e[i]==1);
                  if(i<2)j++;else k++;
               }else{
                  assert(!d[2][i]);
                  s=8*s+(e[i]+2);
               }
               m+=e[i]==1;
            }
            assert(j==1&&k==1&&(m==0||m==4));
            int type=s==0?0:s==18?1:s==4?2:s==32?3:m==4?4:-1;
            assert(type>=0);
            bits|=1<<type;any=true;
        }
        return any;
    }
};
void run(const char*prefix,const char*src,const char*input,const char*dest){
    Source D(prefix,src);
    ifstream in(input,ios::binary);assert(in);
    ofstream out(dest,ios::binary);assert(out);
    map<int,Pools>K;F counts{};Mix19 J;
    set<int> orders,projections;
    ll n=0,rp=0;
    for(int j=0;j<int(D.A.size());j++){
       int v=in.get();assert(v>=0&&v<4);
       int bits=0;
       if(v&1){
           auto&a=D.A[j];auto&r=D.L.at(a.pos-1);
           assert(mass(r)[5]==8);int e=D.index(j,2);
           Pools&k=K.try_emplace(e,D.R.E[e]).first->second;
           Traits t(r,a,2);Grid G(t,D.system(e,j));
           W2 H(t,G);H.run();Fast z(H,k.G);Scan L(k.P,t,J);
           z.run([&](const Datum&a,const Datum&b,const Datum&c){return L.accept(a,b,c);});
           bits=L.bits;n+=L.total;
           for(int i=0;i<5;i++)counts[i]+=(bits>>i)&1;
           if(bits){
               counts[5]++;orders.insert(r.id);projections.insert(a.pos);
               for(auto&[_,u]:z.h)rp+=u;
           }
       }
       out.put(char(bits));
    }
    assert(in.get()==EOF);
    out.close();assert(out);
    cout<<"Matches "<<n<<" "<<rp<<endl;
    for(int b=0;b<5;b++)cout<<"Gram "<<b<<" "<<counts[b]<<endl;
    cout<<"Retained "<<counts[5]<<" "<<projections.size()<<" "<<orders.size()<<endl;
}
}
#ifndef OCTMULTIQUARTERGRAM_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);
    quartergram120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
