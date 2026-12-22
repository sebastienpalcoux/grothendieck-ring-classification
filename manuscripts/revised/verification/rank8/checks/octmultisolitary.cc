// Just conductor 24 at the primitive level for valuation seven.
// Inputs octmultisplit projections, octmultiproper signed lifts and flags.
// Fourth argument writes the remaining unmarked non-pair lifts.
// C++17, assertions enabled.
#define OCTMULTICLIP_INCLUDE
#include "octmulticlip.cc"
namespace solitary120 {
using namespace clip120;
using four120::Z;
using Mat=four120::Mat;

// Sum of 35 shifted moments, doubled except on squares.
// For the local family keep the constant coordinate.
using Sig=array<unsigned char,35>;
Sig combine(Sig a,const Sig&b,int sign=1){
    for(int i=0;i<35;i++)a[i]=(a[i]+sign*b[i])&127;
    return a;
}
struct Values {
    Mat f[8]{};
    Values(F x,int n){
        auto p=local_row(x);
        for(auto&v:p)v=four120::Pair::shrink(v,n);
        for(int g=0;g<8;g++){
            Z a=p[g].inv();f[0][g]=Z{1};
            for(int h=1;h<8;h++)f[h][g]=p[g^h]*a-Z{U(sign(4,h))};
        }
    }
    Sig moments(int s=8,int u=1)const{
        Sig out{};int q=0;
        for(int h=1;h<8;h++)for(int i=0;i<=h;i++){
            U a=0;
            for(int g=0;g<8;g++)a+=(f[h][g]*f[i][g]).a;
            assert(a%(8/s)==0);
            out[q++]=(a/(8/s)*u*u*(h==i?1:2))&127;
        }
        return out;
    }
};
Sig global(F z,int s){
    int m=128/s;
    z=residue(z,m);
    auto inv=power(z,6*m-1,m);assert(times2(z,inv,m)==::one);
    F f[8];f[0]=::one;Sig q{};int i=0;
    for(int h=1;h<8;h++){
        f[h]=residue(times2(act(h,z),inv,m)-sign(4,h)*::one,m);
        for(int k=0;k<=h;k++){
            int t=4*tr(times2(f[h],f[k],2*m));
            q[i++]=(t/(8/s)*(k==h?1:2))&127;
        }
    }
    return q;
}

int mask(int s,int h){
    if(s==1)return 1<<3;
    if(s==2)return (1<<3)|(1<<h);
    if(s==8)return 254;
    int k=0;for(int i=1;i<8;i++)if(sign(h,i^3)>0)k|=1<<i;
    return k;
}
struct Arithmetic {
    Basis W;
    int bad=7;
    void check_induction(){
        int count=0;
        induction(W).each([&](F z){
            z=residue(z,16);
            if(!six120::C.good(z,0,true))return false;
            auto p=second120::profile(z,0,true);assert(p&&p->first==0);
            assert(global(z,8)==Sig{});count++;
            auto inv=power(z,95,16);
            bool variable=false,cross=false;
            for(int h=1;h<8;h++){
                F f=times2(act(h,z),inv,16)-sign(4,h)*::one;
                assert(residue(f,4)==F{});
                for(int g=1;g<8;g++){
                    auto v=residue(act(g,f)-f,16);
                    assert(residue(v,8)==F{});
                    variable|=v!=F{};
                }
                F t=residue(8*f-4*tr(f)*::one,64);
                assert(t[2]==32*(h&1)&&t[6]==0);
                cross|=(t[1]||t[3]);
            }
            assert(variable);
            if(!cross)bad=5;
            return false;
        });
        assert(count);
    }
    // Check all unit sections, counting valuations in uniformizers.
    template<class Fn>void visit(int s,int h,int n,Fn use){
        auto R=kernel(W,mask(s,h));
        for(int i=0;i<n;i++)cut(R);
        Slice L(R,n);
        if(s==4)for(auto&v:L.v)v-=4;
        auto unit=power(half(power(rho,4,64)),n/4,32);
        L.each([&](F z){
            F w=times2(z,unit,128/s);
            if(!six120::C.good(residue(w,16),0,false))return false;
            auto p=second120::profile(w,0,false);assert(p);
            use(w,p->first);
            return false;
        });
    }
    void regular(F z,int m){
        if((m&2)||global(z,8)!=Sig{})return;
        auto inv=power(z,383,64);F a{},b{};
        for(int h:{1,4,5}){
            auto f=times2(act(h,z),inv,64)-sign(4,h)*::one;
            assert(residue(f,4)==F{});
            auto w=radical(f);
            assert(!(w[2]%16)&&!(w[3]%16));
            a[h]=w[2]/4;b[h]=w[3]/4;
        }
        for(int j=0;j<16;j+=2){
            bool ok=true;
            for(int h:{1,4,5}){
                int y=b[h];
                if(rem2(8*a[h]-j*y+32*(h&1),j%4?32:64)||
                       rem2(2*j*y,64))ok=false;
            }
            if(ok){
                int sig=six120::C.masks[m].sig;
                if(sig&1)sig^=255;
                for(int g=0;g<8;g++)assert((sig>>g&1)==(sign(6,g)<0));
            }
        }
    }
    explicit Arithmetic(const Basis&E):W(doubled(E)){
        check_induction();
        visit(8,0,0,[&](F,int m){assert(m&2);});
        visit(8,0,4,[&](F z,int m){regular(z,m);});
        set<pair<Sig,int>> lo,hi;
        for(int n:{0,4,8,12})visit(4,6,n,[&](F z,int m){
            auto q=make_pair(global(z,4),m&2);
            if(n<=4)lo.insert(q);
            hi.insert(q);
        });
        for(auto&[q,k]:lo)for(int j:{0,2})if(!j||!k)
            assert(!hi.count({combine({},q,-1),j}));
    }
};

// An oriented row of N=8V on eight entries of absolute U-value one.
// Add the translated conditions in the regular case only.
struct Weight {
    using Goal=array<array<U,4>,35>;
    static Goal aim(const Values&A){
        Goal out{};int i=0;
        for(int h=1;h<8;h++)for(int k=0;k<=h;k++){
            int s=h==k?1:2;
            auto v=(A.f[h][0]*A.f[k][0])*8;
            for(int g=0;g<8;g++)v=v-A.f[h][g]*A.f[k][g];
            out[i++]={s*v.a&127,s*v.b&127,s*v.c&127,s*v.d&127};
        }
        return out;
    }
    using Raw=array<array<U,4>,7>;
    static Raw raw(const Values&A){
        Raw v{};
        for(int h=1;h<8;h++){
            auto z=A.f[h][0];
            v[h-1]={z.a&63,z.b&63,z.c&63,z.d&63};
        }
        return v;
    }
    // Include the other coset for the local ratios.
    using Key=array<Raw,2>;
    static Key key(const Values&A){
        auto v=raw(A);
        Raw w{};
        for(int h=1;h<8;h++){
            auto z=A.f[h][4];
            w[h-1]={z.a&63,z.b&63,z.c&63,z.d&63};
        }
        return {v,w};
    }
    set<tuple<Goal,Key,int>> regular;
    set<tuple<Goal,Key,Key>> paired;
    void check(const Goal&D,const Values&A,int n,const Values*B=nullptr){
        if(B){
            if(!paired.emplace(D,key(A),key(*B)).second)return;
        }else if(!regular.emplace(D,key(A),n).second)return;
        Tri<9> T(128);T.add({1,1,1,1,1,1,1,1,0});int q=0;
        for(int h=1;h<8;h++)for(int k=0;k<=h;k++){
            int s=h==k?1:2;
            for(int t=0;t<(B?1:8);t++){
                array<U,9> r[4]{};
                for(int g=0;g<8;g++){
                    auto&Y=B&&g>=4?*B:A;
                    int l=B?g%4:g^t;
                    auto w=Y.f[h][l]*Y.f[k][l];
                    r[0][g]=s*w.a;r[1][g]=s*w.b;
                    r[2][g]=s*w.c;r[3][g]=s*w.d;
                }
                for(int i=0;i<4;i++){r[i][8]=D[q][i];T.add(r[i]);}
            }
            q++;
        }
        if(T.A[8][8]!=128)return;
        assert(!B&&n==4);
        for(int i=0;i<16;i+=2)if(i!=8){
            auto W=T;array<U,9> v{};
            for(int g=0;g<8;g++)v[g]=U(8*sign(1,g));
            v[8]=U(-8*i);W.add(v);
            assert(W.A[8][8]!=128);
        }
    }
};
using Token=array<int,4>;
struct Item{
   Sig m;
   int w=0,d=0,z=0;
   Token t;
   bool operator<(const Item&b)const{return tie(w,d,z,m,t)<tie(b.w,b.d,b.z,b.m,b.t);}
};
using Units=vector<Token>;
struct Local{
   static constexpr int m=System::m;
   F x{},bounds{};
   int s,u,h,X,Y;
   Tri<21> L{m};

   set<Item> rows; map<pair<Token,Sig>,vector<F>> fullrows;
   map<pair<int,Sig>,set<Units>> halves,reg;

   Local(System z,int X,int Y,int bad=0): X(X),Y(Y){
       if(X){
           System::Row v{};v[4]=U(-4*signum(X));v[18]=1;z.T.add(v);
       }
       if(Y){
           System::Row v{};v[11]=2*signum(Y);v[18]=1;z.T.add(v);
       }
       for(s=1;s<=8;s*=2)for(u=1;u*u*s<=8;u++)for(h=0;h<8;h++){
           if(s==1&&h)continue;
           if(s==2&&(!h||h==3))continue;
           if(s==4&&!h)continue;
           if(s==8&&h)continue;
           if(u==1){
               if(s==1&&bad)continue;
               if(s==2&&(bad==7||(bad==5&&h!=2&&h!=6)))continue;
               if(s==4&&h<4&&(bad>>(h-1)&1))continue;
           }
           if(s==2&&u==2)continue;
           test(z);
       }
   }
   void test(System a){
       int b=mask(s,h);
       for(int k=0;k<7;k++){
           if(!(b>>label[k]&1))for(int j=0;j<3;j++)a.vanish(k+7*j);
           int n=k==0||k==1||k==4?4096:k==6?4608:8192;
           bounds[k]=isqrt(n/s);
       }
       Tri<21> R(m);
       for(auto v:a.T.A){
           System::Row w{};int j=0;
           for(int i=7;i<21;i++)if(i!=18)w[j++]=v[i];
           assert(j==13);for(int i=0;i<7;i++)w[19-i]=v[i];
           w[20]=v[18];R.add(w);
       }
       R.reduce();L=R;
       if(64*u%int(m/L.A[20][20])==0)rec(0);
   }
   void rec(int i){
      if(i==7){
         auto p=local_row(x);int k=PS::sval(p[0]);
         if(k>=4*(4+ord2(u))||k!=PS::sval(p[4]))return;

         auto a=Values(x,k).moments(s,u);
         Token t{s,u,h,k};if((s==8&&k)||(s==4&&h==6&&k>=8))fullrows[{t,a}].push_back(x);
         if(s==8)reg[{s*u*x[4],a}].insert({t});
         else rows.insert({a,s*u*u,s*u*x[4],s*x[4]*x[4],t});
         return;
      }
      auto&t=L.A[19-i];U y=U(-64*u)*t[20];
      for(int k=0;k<i;k++)y-=t[19-k]*U(x[k]);
      y&=m-1;int q=t[19-i];if(y%q)return;
      int d=m/q,lim=bounds[i],v=-lim+rem2(int(y/q)+lim,d);
      for(x[i]=v;x[i]<=lim;x[i]+=d){
         int r=x[i]-u*X;
         if(i==4&&s*r*r>(8-s*u*u)*(512-2*X*X))continue;
         rec(i+1);
      }
   }
   void complete(){
       for(auto&w:rows)if(w.w==4)halves[{w.d,w.m}].insert({w.t});
       for(auto&w:rows)if(w.w==2){
          for(auto&v:rows)if(v.w==2&&!(v<w))halves[{w.d+v.d,combine(w.m,v.m)}].insert({w.t,v.t});
       }
   }
   bool check(Weight&weights,const Sig&z,const Weight::Goal&D){
       bool ok=false;
       auto a=reg.find({8*X,z});
       if(a!=reg.end())for(auto&v:a->second){
           ok=true;auto t=v.front();
           int n=t[3];assert(n%4==0);
           if(n)for(auto&x:fullrows.at({t,z}))
               weights.check(D,Values(x,n),n);
       }
       for(auto&[k,v]:halves){
           auto b=combine(z,k.second,-1);
           auto t=halves.find({8*X-k.first,b});
           if(t==halves.end())continue;
           for(auto&p:v)for(auto&q:t->second){
               ok=true;
               assert(p.size()==1&&q.size()==1);
               for(auto u:{p[0],q[0]})
                   assert(u[0]==4&&u[1]==1&&(u[2]==5||u[2]==6)&&u[3]%4==0);
               if(p[0][2]==5||q[0][2]==5||p[0][3]<8||q[0][3]<8)continue;
               for(auto&x:fullrows.at({p[0],k.second}))
                   for(auto&y:fullrows.at({q[0],b})){
                       if(x[4]+y[4]!=2*X||x[1]*x[1]+y[1]*y[1]>1024)continue;
                       Values B(y,q[0][3]);
                       weights.check(D,Values(x,p[0][3]),p[0][3],&B);
                   }
           }
       }
       return ok;
   }
};

using Key=array<int,5>;
void run(const char*prefix,const char*records,const char*flags,const char*output){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto L=catalog(prefix);auto O=basefour::orders(5,0);
    ifstream f(records,ios::binary),g(flags,ios::binary);assert(f&&g);
    ofstream out(output,ios::binary);assert(out);
    Signed a;Clip C;
    map<Key,map<F,int>> cases;
    set<int> positions;
    int n=0,used=0,kept=0;set<int> ids,orders;set<Basis> lattices;
    while(a.read(f)){
        int k=g.get();assert(k>=0&&k<=3);++n;
        auto&r=L.at(a.pos-1);auto&p=r.p;
        if(k||pairmask(r))continue;
        if(p[3]||!p[4]||p[5]||p[6]){
            a.write(out);kept++;ids.insert(a.pos);orders.insert(r.id);
            lattices.insert(r.E);continue;
        }
        assert(!p[0]&&!p[1]&&!p[2]&&!p[7]&&!p[10]&&!p[11]);
        assert(p[4]==D/2&&p[12]==D/2&&p[13]==D/2);
        assert((p[8]==-10*2048&&(p[9]==D||p[9]==28*2048))||
               (p[8]==-14*2048&&p[9]==D));
        auto x=column(r,a);int y=a.xy[10];
        assert((!x[4]||abs(x[4])==16)&&(!y||abs(y)==16));
        int i=C.tighten(r,a,2);
        cases[{a.pos-1,i,x[4],y,r.id}][x]++;
        positions.insert(a.pos);++used;
    }
    assert(n==1596662&&f.eof()&&g.get()<0&&used==42864);
    out.close();assert(out&&kept==385066);
    vector<Arithmetic> ar;
    for(auto&E:C.E)ar.emplace_back(E);
    Weight weights;
    int remain=0;
    for(auto&[k,xs]:cases){
        auto [pos,i,x,y,id]=k;
        System u;u.parity(O.at(id),C.E.at(i));u.known(L.at(pos).p);
        Local A(u,x,y,ar.at(i).bad);A.complete();
        map<pair<Sig,Weight::Goal>,int> groups;
        for(auto&[c,count]:xs){
            Values I(c,0);
            for(int h=1;h<8;h++)for(auto&t:I.f[h])assert(t.div(4));
            groups[{combine({},I.moments(),-1),Weight::aim(I)}]+=count;
        }
        for(auto&[b,count]:groups)if(A.check(weights,b.first,b.second))remain+=count;
    }
    cout<<"Remaining "<<kept<<" "<<ids.size()<<" "<<orders.size()<<" "
        <<lattices.size()<<endl;
    cout<<"Solitary "<<used<<" "<<positions.size()<<" "<<ar.size()<<" "
        <<cases.size()<<" "<<remain<<" "<<weights.regular.size()<<" "<<weights.paired.size()<<endl;
}
}
#ifndef OCTMULTISOLITARY_INCLUDE
int main(int argc,char**argv){
    assert(argc==5);solitary120::run(argv[1],argv[2],argv[3],argv[4]);
}
#endif
