// Three half masses at order sixteen. C++17 with assertions enabled.
// Use the records of octmultisection and octmultifork.
#define OCTMULTIFORK_INCLUDE
#include "octmultifork.cc"
namespace triple120{
using namespace section120;
using lift120::Signed;
using fork120::mode;
struct Angular{
   Bounds32 Z;
   vector<pair<Line,ll>> extra;
   map<pair<array<int,17>,int>,bool> done;
   Angular():Z(light120::bounds()){
       ll x,y,t,h;Coeff a{},b{};
       ifstream f("octmultitriple.txt");assert(f);
       while(f>>x>>y>>t>>h){
           assert(max({abs(x),abs(y),abs(t)})<=100000000&&t>=0);
           assert(0<=h&&h<=10000000);
           for(int i=0;i<7;i++){
              ll c;assert(f>>c&&abs(c)<=20000);
              a[i]=-c*c;b[i]=20000*c-100*h*sign(2,i+1);
           }
           extra.emplace_back(Line(Cut(100*x,100*(y-h),100*t,0,a,b),true),h*100);
       }
       assert(f.eof()&&extra.size()==4);
   }
   bool test(const LowRecord&r,int rhs){
       auto[it,fresh]=done.emplace(make_pair(light120::power_data(r),rhs),false);
       if(fresh){
           Spec a{};auto o=slots();a[o[0]]=D;
           for(int i=1;i<18;i++)a[o[i]]=r.p[i-1];
           int mask=1023;
           for(auto&v:Z.V)mask&=v.mask(v.val(a,2));
           for(auto&[v,h]:extra)
              mask&=v.mask(v.val(a,2)-denom*((rhs*h+9999)/10000));
           it->second=!mask;
       }
       return it->second;
   }
};

// The three residue coordinates are taken only on the active modes.
void half_entry(const LowRecord&r,const Basis&A,int code){
    assert(code==7||code==11);
    int span=1;
    auto add=[&](F a,int k){
        auto v=radical(a);int t=0;
        for(int j=0;j<4;j++)if(code>>j&1){
           int b=v[j==0?4:j==1?6:j==2?5:7];
           assert(!(b%(8<<k)));
           t|=rem2(b/(8<<k),2)<<j;
        }
        int h=span;for(int j=0;j<16;j++)if(h>>j&1)span|=1<<(j^t);
    };
    for(auto x:r.E)add(x,0);
    for(auto x:A)for(int k=0;k<=5;k++){
       add(x,k);x=times2(x,x,4096);
    }
    assert(span&2);
    for(int j=0;j<4;j++)if(code>>j&1){
        bool unit=false;
        for(int t=0;t<16;t++)if((span>>t&1)&&(t>>j&1))unit=true;
        assert(unit);
    }
}

// Shifted local ratios on the orbit, using all eight translates.
bool local(const F&x,int n){
    auto c=local_row(x);
    for(auto&z:c)z=four120::Pair::shrink(z,n);
    Z v[8][8]{};
    for(int g=0;g<8;g++){
       auto iv=c[g].inv();v[0][g]=four120::root[0];
       for(int h=1;h<8;h++)
          v[h][g]=iv*c[h^g]-v[0][g]*sign(h,4);
    }
    for(int h=1;h<8;h++)for(int k=0;k<=h;k++){
       Z t{};for(int g=0;g<8;g++)t=t+v[h][g]*v[k][g];
       if(!t.div(h==k?64:32))return false;
    }
    return true;
}
struct Extreme:System{
    F x{},lim{32,32,32,32,22,22,24};
    int reached=0,tests=0;
    explicit Extreme(const System&B):System(B){
        Tri<N> Q(m);
        for(auto&r:T.A){
           Row v{};int k=0;
           for(int i=7;i<N;i++)if(i!=16)v[k++]=r[i];
           assert(k==13);
           for(int i=0;i<7;i++)v[19-i]=r[i];
           v[20]=64*r[16];Q.add(v);
        }
        Q.reduce();T=Q;
        if(T.A[20][20]==m)rec(0);
    }
    void rec(int i){
        if(i==7){
           auto c=local_row(x);int n=PS::sval(c[0]);
           if(n<=0||n>=20||n%2||PS::sval(c[4])!=n)return;
           tests++;
           if(local(x,n)){assert(n==4);reached++;}
           return;
        }
        auto&r=T.A[19-i];U t=U(-r[20]);
        for(int j=0;j<i;j++)t-=r[19-j]*U(x[j]);
        t&=m-1;
        int d=r[19-i];if(t%d)return;
        int step=m/d;
        for(int k=-lim[i]+rem2(int(t/d)+lim[i],step);k<=lim[i];k+=step){
            x[i]=k;rec(i+1);
        }
    }
};
void verify_four(const Basis&E){
    auto W=doubled(E);
    set<int> J;
    induction(W).each([&](F z){
        if(six120::C.good(z,0,true))J.insert(gcd(radical(z)[4],16));
        return false;
    });
    auto L=kernel(W,254);
    for(int i=0;i<4;i++)cut(L);
    auto k=power(rho,4,16);
    bool hit=Slice(L,4).each([&](F z){
        z=residue(z,16);
        if(!J.count(gcd(radical(times2(k,z,16))[4],16)))return false;
        if(!six120::C.good(z,4,false))return false;
        auto q=profile(z,4,false);assert(q);
        return leading2(q->first,q->second);
    });
    assert(!hit);
}

int which(const LowRecord&r){
    int h=0;
    for(int i=0;i<4;i++)if(r.p[3+i]){
       if(r.p[3+i]!=D/2)return 0;
       h|=1<<i;
    }
    return h==7||h==11||h==13?h:0;
}

void run(const char*projection,const char*signed_file,const char*destination){
    low120::init();
    second120::normalizer=prod(global120::generators[4],global120::generators[4]);
    auto O=basefour::orders(5,0);
    Angular angle;
    auto R=lift120::records(projection);
    map<Basis,fork120::Values> data;
    map<pair<int,Basis>,System> rows;
    vector<int> saved(R.size()+1,-1);
    map<int,array<int,3>> count;
    set<int> U,I,exception;set<Basis> E,H;
    set<F> coefficients;
    int n=0,keep=0,tests=0,reached=0;
    ifstream file(signed_file,ios::binary);assert(file);
    ofstream dst(destination,ios::binary);assert(dst);
    Signed v;
    while(v.read(file)){
       n++;
       auto&r=R.at(v.pos-1);
       auto&p=r.p;int h=which(r);
       if(h){
          int&k=saved[v.pos];
          if(k<0){
             assert(!p[0]&&!p[1]&&!p[2]&&!p[7]);
             auto& b=data.try_emplace(r.E,r.E).first->second;
             assert(b.valid);
             F mass{};for(int i=0;i<4;i++)mass[i]=p[3+i]/(D/4);
             int a=h==7?5:h==11?1:4;
             assert(!b.pair(mass,a));
             if(h!=13)half_entry(r,O.at(r.id),h);
             auto[t,fresh]=rows.try_emplace(make_pair(r.id,r.E));
             if(fresh)t->second.parity(O.at(r.id),r.E);
             auto B=t->second;B.known(p);
             assert(B.divisible(64));
             k=B.test();
          }
          int y3=abs(v.xy[10]),y7=abs(v.xy[11]);
          if(h==11)assert((y3==0||y3==16)&&(y7==0||y7==16));
          if(h==7)assert(v.xy[9]==0&&(y3==0||y3==16));
          int rhs=h==11?2405:h==7?(y3==16?2405:3000):(y7==16?2405:2900);
          bool ok=v.xy[8]==-16&&angle.test(r,rhs);
          if(!ok){
             assert(h==11);
             if(exception.insert(v.pos).second){
                auto B=rows.at({r.id,r.E});B.known(p);
                Extreme x(B);tests+=x.tests;reached+=x.reached;
                if(H.insert(r.E).second)verify_four(r.E);
             }
             F x{};for(int i=0;i<6;i++)x[i]=v.xy[i];
             assert(!(p[8]%2048));x[6]=p[8]/2048;x[7]=32;
             if(coefficients.insert(x).second){
                assert(local(x,0));
                auto c=local_row(x);
                for(int g=0;g<8;g++)for(int j=1;j<8;j++)
                    assert((c[g^j]*c[g].inv()-four120::root[0]*sign(4,j)).div(4));
             }
          }
          count[h][ok?0:1]++;
          if(k){count[h][2]++;continue;}
       }
       v.write(dst);keep++;U.insert(v.pos);I.insert(r.id);E.insert(r.E);
    }
    dst.close();assert(file.eof()&&dst&&n==4283938);
    for(auto&[h,c]:count){
       cout<<"Triple "<<h;for(int x:c)cout<<" "<<x;cout<<endl;
    }
    cout<<"Extreme "<<exception.size()<<" "<<H.size()<<" "<<coefficients.size()
        <<" "<<tests<<" "<<reached<<endl;
    cout<<"Triple left "<<U.size()<<" "<<I.size()<<" "<<E.size()<<" "<<keep<<endl;
}
}
#ifndef OCTMULTITRIPLE_INCLUDE
int main(int argc,char**argv){
   assert(argc==4);
   triple120::run(argv[1],argv[2],argv[3]);
}
#endif
