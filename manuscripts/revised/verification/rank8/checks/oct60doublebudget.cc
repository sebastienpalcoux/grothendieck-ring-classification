// Two scales for the last involution in order 32.
#define OCT60_TRANSITIVE_EXTRA
#include "oct60transitive.cc"

namespace doublebudget1791 {
using namespace gg;
namespace sn=sixnorm1791;
namespace ts=twosupport1791;
using Row=sn::Row;
using C=sn::C;
using D=sn::D;
using Phases=span1791::Phases;
using Rows=vector<const Orbit*>;

bool odd(const C&c){return (c[0]*c[0]+c[1]*c[1])&1;}
bool regular(const C&c){
    for(int j=0;j<8;j+=2)if((c[j]-4*c[j+1])%8)return false;
    return true;
}
C row(const Orbit*o){return ts::row(o->rows[0],0,0);}
const Orbit* mixed(const Basis&H,const Regular&w,const Phases&p){
    assert(fiveorbit1791::classes5(w,p,true)==16);
    transitive1791::primitive(p);
    const Orbit*K=nullptr;
    assert(p[0].cost[3]==384);
    auto rows=ynorm1791::list(H,p[0]);
    for(auto&x:rows){
        if(x.o->cost[1]||!x.t||!transitive1791::bessel(x,p[0]))continue;
        assert(x.n==8);
        if(transitive1791::real(x)){
            assert(x.t==4);
            int q=0;
            for(int a:x.r){assert(!(a%4));q+=a*a;}
            assert(q==16);
        }else{
            assert(x.t==2&&(8/x.k)*x.o->cost[3]==256);
            assert(!x.o->cost[2]&&!x.o->cost[4]);
            assert(abs(ynorm1791::parts(x.r)[1])==4);
            if(regular(x.c)){
                if(!K)K=x.o;
                assert(K==x.o&&x.k==2);
                for(int j=0;j<4;j++)assert(!x.c[2*j]&&abs(x.c[2*j+1])==2);
            }
        }
    }
    assert(K);
    return K;
}

// Projective residues of the two pairs.
void pairs(const Basis&A,const wjoint::Vacuum&v){
    using namespace contactpair1791;
    Basis B=gain::sum_order(A);
    vector<F> L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    set<contactpair1791::M> doubles,contact,target;
    auto visit=[&](auto&&self,int i,F a)->void{
        if(i<8){
            for(int j=0;j<16;j+=D[i][i],a=a+D[i])self(self,i+1,a);
            return;
        }
        a=gain::reduce(a,16);
        if(residue(a)!=one||ts::projective(a,16)!=a||rem(pairing(a,one),32))return;
        for(auto c:ts::classes16(a)){
            contactpair1791::M b=moment(a);
            contactpair1791::M z=add(b,{expand(b.first,G[4]),expand(b.second,G[4])});
            doubles.insert(add(z,z));
            if(c.code==510)contact.insert(pair_sum(b));
        }
    };
    visit(visit,0,{});
    for(auto&q:v.q){
        contactpair1791::M x=moment(q);
        contactpair1791::M r=add({(-8)*x.first,8*x.second},pair_sum(x),-1);
        for(auto&h:contact)target.insert(add(r,h,-1));
    }
    for(auto&a:doubles)assert(!target.count(a));
    assert(doubles.size()==4&&contact.size()==4&&target.size()==4);
}

// Scale four, with the cost of the mixed orbit already subtracted.
void shorter(const Regular&w,const Shell&p){
    auto q=p;
    q.cost[3]-=256;
    sn::Search a(w,q);
    int checked=0,contact=0,left=0;
    a.inspect([&](const Vec<6>&ls){
        ++checked;
        auto cap=q.cost;
        map<int,int> size;
        for(int h:ls)if(h>=0){
            auto&o=a.options[h];
            cap=minus5(cap,o.cost);
            size[h]+=o.rows.size();
        }
        set<int> hit;
        for(auto&[h,m]:size){
            auto&[c,d]=a.options[h].rows[0];
            if(ynorm1791::sum(d)&&(m>=8||
               (m>=4&&!odd(c)&&ynorm1791::action(c,4)&&d[2]==d[0]&&d[3]==d[1])))
               hit.insert(h);
        }
        if(hit.empty())return;
        ++contact;
        assert(cap[1]==p.cost[1]);
        if(cap[2]+cap[4]<64)return;
        ++left;
        assert(hit.size()==1);
        int n1=0,n2=0;
        for(auto&[h,m]:size){
            auto&r=a.options[h].rows;
            if(hit.count(h))assert(m==8);
            for(auto&[c,d]:r){
                assert(odd(c));
                int u=d[0]*(d[0]-d[2]);
                if(!u)continue;
                if(hit.count(h)){
                    assert(u==1);
                    n1+=m/int(r.size());
                }else{
                    assert(u==2&&m==4&&r.size()==4);
                    assert(sn::translate({c,d},4)!=sn::translate({c,d},0));
                    n2++;
                }
            }
        }
        assert(n1==2&&n2==2);
    });
    assert(checked==128&&contact==65&&left==5);
}

// The fourth-rotation congruence on translated basis vectors.
void parity(const Basis&H,const Shell&p,bool weak=false){
    for(auto o:p.rows)for(auto&u:o->rows){
        C c=ts::row(u,0,0);
        assert(regular(c)&&c[0]+c[2]+c[4]+c[6]==0);
    }
    unsigned allowed=65535;
    for(auto a:H)for(auto&g:G){
        F x=expand(a,g),y=expand(x*x*x*x,G[4]);
        F t=y+expand(y,G[1]);
        array<F,4> r;
        for(int j=0;j<4;j++){
            r[j]=expand(x,G[2*j])-expand(x,G[2*j+1]);
            assert(gain::div(r[j],8));
            F u=expand(y,G[2*j]),v=expand(y,G[2*j+1]);
            assert(gain::div(u-v,64)&&gain::div(u+v-t,16));
        }
        for(int k=0;k<16;k++){
            F b{};
            for(int j=0;j<4;j++)if(k>>j&1)b=b+r[j];
            if(!gain::div(b,16))allowed&=~(1u<<k);
        }
    }
    for(unsigned k=0;k<16;k++)if(allowed>>k&1){
       if(weak)assert(((k&1)+(k>>1&1)+(k>>2&1)+(k>>3))%2==0);
       else assert(k%4==k/4);
    }
}

// Scale eight. The first entry is the weight, the next six are
// correlations. The final eighteen are the two rotation residues
// at three columns for three local ratios, scaled to modulus 256.
struct Code{
  array<uint8_t,25> x{};
  bool operator<(const Code&b)const{return x<b.x;}
  bool operator==(const Code&b)const{return x==b.x;}
  Code operator+(const Code&b)const{Code z;for(int i=0;i<25;i++)z.x[i]=x[i]+b.x[i];return z;}
  Code operator-(const Code&b)const{Code z;for(int i=0;i<25;i++)z.x[i]=x[i]-b.x[i];return z;}
  void entry(const C&c,D d,int ind=-1){
      if(!d[0])return;
      int k=7;
      if(ind<0){
         for(int g=0;g<3;g++)x[g]+=d[0]*d[g];
         for(int g=0;g<4;g++)x[3+g]+=d[0]*c[2*g+1];
      }
      auto f=ts::rat(ts::rot(c));
      for(int a:{2,4,6})for(int g=0;g<3;g++){
        auto r=f[a].red(128);
        x[k++]+=4*d[0]*d[g]*r.a;
        x[k++]+=2*(d[0]*d[g]-(ind==0&&g==0?64:0))*(r*r).a;
      }
  }
};
struct Option{
  Code z{};
  int n=0;bool contact=false;
};
int sq(int x){return x*x;}
template<class V>int ss(const V&v){int n=0;for(auto x:v)n+=x*x;return n;}
// Repeated signed row orbits may be grouped to record contact at
// three. The special orbit K has eight labels even if its rows repeat.
vector<Option> choices(C c,int m,bool K,bool weak){
    int n=c[0]*c[0]+c[1]*c[1],s=1;while(n%4==0){n/=4;s*=2;}
    assert(s<=8);int step=max(1,s/2);vector<Option> a;
    for(int i=-4;i<=4;i+=step)for(int j=-4;j<=4;j+=step)
    for(int k=-4;k<=4;k+=step)for(int l=-4;l<=4;l+=step){
       if(weak?(i+j+k+l)%2:((i-k)%2||(j-l)%2))continue;
       D d{i,j,k,l};if(!K&&!ss(d))continue;
       if(K&&(weak?(i+j+k+l!=0):(i+k||j+l||i*i+j*j>1)))continue;
       set<Row> orbit;bool min=true;Row t{c,d};
       for(int g=0;g<8;g++){
          auto r=sn::translate(t,g);
          if(r.first==c&&r.second<d){min=false;break;}
          orbit.insert(r);
       }
       if(!min)continue;
       int h=int(orbit.size());
       for(int j=h;j<=8;j+=h){
          if(K?j!=8:(j!=h&&j!=4&&j!=8))continue;
          if(j>m||j*ss(d)>96)continue;
          auto p=ynorm1791::parts(d);
          if(j*sq(p[0])>96||j*sq(p[1])>96||j*(sq(p[2])+sq(p[3]))>96)continue;
          bool contact=!K&&p[0]&&(j==8||(j==4&&s>=2&&ynorm1791::action(c,4)&&!p[2]&&!p[3]));
          if(!K&&j!=h&&!contact)continue;
          Option t{};t.contact=contact;t.n=j;
          for(int b=0;b<j;b+=h)for(auto&r:orbit){
             t.z.entry(r.first,r.second);
          }
          a.push_back(t);
       }
    }
    return a;
}
struct Piece{
    Code z{};bool contact=false;
    bool operator<(const Piece&b)const{return z.x!=b.z.x?z.x<b.z.x:contact<b.contact;}
};
using Menu=vector<Piece>;
struct Cell{
  vector<Option> opt;
  Menu vals;
  Cell(C c,int m,bool K,bool weak){
      opt=choices(c,m,K,weak);
      vector<set<Piece>> bysize(m+1);
      bysize[0].insert(Piece{});
      for(auto&t:opt)for(int n=0;n+t.n<=m;n++)for(auto&x:bysize[n]){
          if(x.z.x[0]+t.z.x[0]>24)break;
          bysize[n+t.n].insert({x.z+t.z,x.contact||t.contact});
      }
      set<Piece> all;
      for(int j=K?m:0;j<=m;j++)all.insert(bysize[j].begin(),bysize[j].end());
      vals.assign(all.begin(),all.end());
  }
};
struct Search{
    bool weak=false;
    map<pair<C,int>,Cell> cells;
    Code y;
    vector<const Menu*> opts;
    Menu& get(C c,int m,bool K=false){
       auto[it,f]=cells.try_emplace({c,K?-m:m},c,m,K,weak);return it->second.vals;
    }
    void init(C c){
       y.x[0]=24;
       for(int j=0;j<4;j++)y.x[3+j]=4*c[2*j+1];
       for(int g=0;g<2;g++){
          auto u=c;if(g)for(int j=1;j<8;j+=2)u[j]*=-1;
          Code r;r.entry(u,{g?2:6,0,0,0},g);y=y-r;
       }
    }

    void exclude(){
       sort(opts.begin(),opts.end(),[](auto a,auto b){return a->size()>b->size();});
       vector<const Menu*> g[2];long long n[2]={1,1};
       for(auto t:opts){
           int i=n[0]>n[1];
           n[i]=min(1LL<<30,n[i]*min<long long>(1LL<<30,t->size()));
           g[i].push_back(t);
       }
       map<Code,bool> a;
       auto rec=[&](auto&&self,int i,int j,Code r,bool hit)->void{
          if(j==(int)g[i].size()){
             if(!i)a[r]|=hit;
             else{
                auto it=a.find(y-r);
                assert(it==a.end()||(!hit&&!it->second));
             }
             return;
          }
          for(auto&t:*g[i][j]){
             if(r.x[0]+t.z.x[0]>24)break;
             self(self,i,j+1,r+t.z,hit||t.contact);
          }
       };
       rec(rec,0,0,{},false);rec(rec,1,0,{},false);
    }
};

// Complete all phase-one costs and assign the four columns of 8W.
int longer(const Basis&H,const Regular&w,Phases p,const Orbit*K){
    auto b=sn::squares(H);
    for(int k=0;k<6;k++){
        auto&v=p[k].rows;
        v.erase(remove_if(v.begin(),v.end(),[&](auto t){
            return (k>=2&&!sn::even(*t,b))||!regular(row(t));
        }),v.end());
    }
    parity(H,p[0]);
    vector<Rows> sel;
    assert(fiveorbit1791::classes5(w,p,true,0,&sel)==16);
    Search a;
    a.init(ts::row(w.a[0],0,0));
    int n=0;
    for(auto r:sel){
        auto cost=p[0].cost;
        for(auto o:r)cost=minus5(cost,o->cost);
        auto rec=[&](auto&&self,int i,D5 cap)->void{
            if(cap==D5{}){
                map<const Orbit*,int> m;
                for(auto o:r)m[o]+=o->rows.size();
                if(m[K]<8)return;
                ++n;m[K]-=8;
                a.opts.clear();
                a.opts.push_back(&a.get(row(K),8,true));
                for(auto&[o,j]:m)if(j)a.opts.push_back(&a.get(row(o),j));
                a.exclude();
                return;
            }
            for(int h=i;h<int(p[0].rows.size());h++){
                auto o=p[0].rows[h];
                if(!below(o->cost,cap))continue;
                r.push_back(o);self(self,h,minus5(cap,o->cost));r.pop_back();
            }
        };
        rec(rec,0,cost);
    }
    assert(sel.size()==42&&n==58);
    return n;
}
void test(const Basis&H,const Regular&w,Phases&p){
    const Orbit*K=mixed(H,w,p);
    shorter(w,p[0]);
    longer(H,w,p,K);
}
template<class Action>void run(Action action){
    int total=0,cut=0;set<int> orders;
    const energy1791::Key triple={32,32,24,24,24,0,0,32,32,-16,-16,-16};
    transitive1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==triple&&j==32){
            assert(!z[R+3]);
            for(int k=2;k<5;k++)assert(!z[V+k]);
            if(!cut){
                assert((ynorm1791::units(H)==set<int>{120,128,129,262,263,510}));
                pairs(H,v);
            }
            test(H,e.w,p);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    cout<<"Double budget "<<cut<<" "<<total<<" "<<orders.size()<<endl;
    assert(cut==4&&total==148&&orders.size()==9);
}
}
#ifndef OCT60_DOUBLEBUDGET_EXTRA
int main(){wide::init();energy1791::read();doublebudget1791::run([](auto&&...){});}
#endif
