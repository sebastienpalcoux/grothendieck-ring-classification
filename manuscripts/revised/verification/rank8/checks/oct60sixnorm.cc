// Conductor 60. Input as in oct60twosupport.py.
#define OCT60_FOURPHASE_EXTRA
#include "oct60fourphase.cc"
namespace sixnorm1791{
using namespace gg;
namespace ts=twosupport1791;
using Phases=span1791::Phases;
using C=ts::R;
using D=Vec<4>;
using Row=pair<C,D>;

using Weights=vector<pair<F,F>>;
Weights squares(const Basis&H){
    Weights v;
    for(auto a:H){
        auto b=a*a;
        for(int j=0;j<4;j++){
            auto x=expand(b,G[2*j]),y=expand(b,G[2*j+1]);
            v.push_back({x+y,x-y});
        }
    }
    return v;
}
bool divides(F a,int m){
    for(int x:a)if(x%m)return false;
    return true;
}
bool even(const Orbit&o,const Weights&v){
    auto c=o.rows.front();
    for(int h=0;h<int(v.size());h+=4){
        F x{},y{};
        for(int i=0;i<4;i++){
            x=x+c[2*i].a*v[h+i].first;
            y=y+c[2*i].b*v[h+i].second;
        }
        if(!divides(y,32)||!divides(x+s*y,64))return false;
    }
    return true;
}

Row translate(Row x,int g){
    auto&[c,d]=x;
    C b{};
    D r{};
    for(int j=0;j<4;j++){
        int l=(j+4-g/2)%4,t=1-2*(g&1);
        b[2*j]=c[2*l];
        b[2*j+1]=t*c[2*l+1];
        r[j]=t*d[l];
    }
    for(int v:b)if(v){
        if(v<0){
            for(int&u:b)u=-u;
            for(int&u:r)u=-u;
        }
        break;
    }
    return {b,r};
}

// Two off-diagonal scalar products, four mixed products,
// then three columns against three ratios and their squares.
// All coordinates are scaled to residues modulo 256.
struct Residue{
    array<uint8_t,24> t{};
    friend Residue operator+(Residue a,const Residue&b){
        for(int i=0;i<24;i++)a.t[i]+=b.t[i];
        return a;
    }
    friend Residue operator-(Residue a,const Residue&b){
        for(int i=0;i<24;i++)a.t[i]-=b.t[i];
        return a;
    }
    void add(const C&c,const D&d,int ind=-1){
        if(!d[0])return;
        if(ind<0){
            for(int j=1;j<=2;j++)t[j-1]+=d[0]*d[j];
            for(int j=0;j<4;j++)t[j+2]+=d[0]*c[2*j+1];
        }
        int k=6;
        auto f=ts::rat(ts::rot(c));
        for(int j=0;j<3;j++)for(int h:{2,4,6}){
            int a=d[0]*d[j],b=a-(ind==0&&j==0?16:0);
            auto u=f[h].red(32);
            t[k++]+=16*a*u.a;
            t[k++]+=8*b*(u*u).a;
        }
    }
};
struct Option{
    D5 cost{};
    int weight=0;
    vector<Row> rows;
    Residue key;
    void add(const Row&v){
        rows.push_back(v);
        auto&[c,d]=v;
        weight+=d[0]*d[0];
        auto z=ts::cost(c);
        for(int i=0;i<5;i++)cost[i]+=z[i];
        key.add(c,d);
    }
};
struct Part{
    Residue key;
    Vec<3> ids;
    D5 rest;
};

struct Search{
    D5 cap;
    vector<Option> options;
    Residue target;
    vector<Part> sets[4];
    vector<Row> induction;
    Search(const Regular&w,const Shell&p):cap(p.cost){
        auto a=ts::row(w.a[0],0,0);
        for(int j=0;j<4;j++)target.t[j+2]=2*a[2*j+1];
        for(int g=0;g<2;g++){
            auto c=a;
            if(g)for(int i=1;i<8;i+=2)c[i]=-c[i];
            D d={g?1:3,0,0,0};
            Residue b;b.add(c,d,g);target=target-b;
            induction.push_back({c,d});
        }

        for(auto o:p.rows){
            C c=ts::row(o->rows[0],0,0);
            for(int i=-2;i<=2;i++)for(int j=-2;j<=2;j++)
            for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++){
                if(!(i||j||k||l))continue;
                Row r={c,{i,j,k,l}};
                auto a=translate(r,0);
                set<Row> orbit;
                bool first=true;
                for(int g=0;g<8;g++){
                    auto b=translate(r,g);
                    if(b.first==a.first&&b.second<a.second){first=false;break;}
                    orbit.insert(b);
                }
                if(!first)continue;
                Option t;
                for(auto&b:orbit)t.add(b);
                assert(t.weight>0);
                if(t.weight<=6&&below(t.cost,cap))options.push_back(move(t));
            }
        }
    }
    void fill(){
        auto gen=[&](auto&&self,int i,int l,int q,const Part&e)->void{
            sets[q].push_back(e);
            if(q==3)return;
            for(int h=i;h<int(options.size());h++){
                auto&o=options[h];if(q+o.weight>3||!below(o.cost,e.rest))continue;
                Part t=e;t.key=t.key+o.key;t.ids[l]=h;t.rest=minus5(e.rest,o.cost);
                self(self,h,l+1,q+o.weight,t);
            }
        };
        gen(gen,0,0,0,{{},{-1,-1,-1},cap});
        for(auto&s:sets)sort(s.begin(),s.end(),[](auto&a,auto&b){return a.key.t<b.key.t;});
    }
    bool test(const Vec<6>&v)const{
        Gs u[4]{},r[4]{};
        Ga products[4][8][8]{};
        auto add=[&](const Row&t,int h){
            auto&[c,d]=t;
            if(!d[0])return;
            auto y=ts::rat(ts::rot(c));
            for(int j=0;j<4;j++)for(int k=1;k<8;k++){
                auto f=y[k].red(32);
                int a=d[0]*d[j],b=a-(h==0&&j==0?16:0);
                u[j][k]=u[j][k]+f*a;
                r[j][k]=r[j][k]+(f*f)*b;
                for(int l=k;l<8;l++){
                    auto&g=products[j][k][l];
                    g=g+(f*y[l].red(16))*a;
                }
            }
        };
        for(int h=0;h<2;h++)add(induction[h],h);
        for(int t:v)if(t>=0)for(auto&r:options[t].rows)add(r,-1);
        for(int j=0;j<4;j++)for(int k=1;k<8;k++){
            if(!u[j][k].zero(16)||!r[j][k].zero(32))return false;
            for(int l=k;l<8;l++)if(!products[j][k][l].zero(16))return false;
        }
        return true;
    }
    template<class Action> int inspect(Action act){
        fill();
        set<Vec<6>> found;
        auto join=[&](const Part&r,int k){
            auto key=(target-r.key).t;auto&s=sets[k];
            auto i=lower_bound(s.begin(),s.end(),key,[](auto&a,auto&h){return a.key.t<h;});
            for(;i!=s.end()&&i->key.t==key;i++){
                if(!below(minus5(cap,i->rest),r.rest))continue;
                Vec<6> a;
                copy(r.ids.begin(),r.ids.end(),a.begin());
                copy(i->ids.begin(),i->ids.end(),a.begin()+3);
                sort(a.begin(),a.end());
                if(found.insert(a).second && test(a))act(a);
            }
        };
        // Every partition of six is covered by one of the three splits.
        for(auto&a:sets[3])join(a,3);
        for(int i=0;i<int(options.size());i++){
            auto&o=options[i];
            if(o.weight>=4)join({o.key,{i,-1,-1},minus5(cap,o.cost)},6-o.weight);
            if(o.weight==2)for(int j=0;j<=i;j++){
                if(options[j].weight!=2)continue;
                auto a=minus5(cap,o.cost);
                if(!below(options[j].cost,a))continue;
                join({o.key+options[j].key,{i,j,-1},minus5(a,options[j].cost)},2);
            }
        }
        return found.size();
    }
    int check(){return inspect([](const Vec<6>&){assert(false);});}
};

bool shortcase(int j,const Z&z){
    return (j==54||j==60||j==62)
        && z[T]==P&&z[V]==P&&z[R]==P/2
        && z[T+2]==3*P/4&&z[T+3]==3*P/4&&z[T+4]==3*P/4;
}

template<class Action>void run(Action action){
    int total=0,changed=0,evenCuts=0,shortCuts=0,checked=0;
    set<int> orders;
    fourphase1791::run([&](int j,const Basis&H,const Z&z,int mask,
           transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        bool erased=false;
        auto u=squares(H);
        for(int k=2;k<6;k++){
            auto&rows=p[k].rows;
            auto n=rows.size();
            rows.erase(remove_if(rows.begin(),rows.end(),[&](auto r){
                return !even(*r,u);
            }),rows.end());
            erased|=n>rows.size();
        }
        if(erased){
            ++changed;
            if(fourphase1791::test(z,e.w,p)){++evenCuts;return;}
        }
        if(shortcase(j,z)){
            assert((!z[T+1]&&z[V+1]==-P)||(z[T+1]==P&&z[V+1]==P));
            // The ratio lambda_sigma has odd real part (constant
            // modulo four) and imaginary part of valuation two.
            auto a=e.w.a[0];int unit=0;
            for(int l=0;l<4;l++){
                int i=2*l;
                Ga f=ts::rat(ts::rot(translate({ts::row(a,0,0),{}},i).first))[2];
                if(!l)unit=f.a&3;
                assert((unit&1)&&(f.a&3)==unit&&(f.b&7)==4);
            }
            Search search(e.w,p[0]);
            checked+=search.check();
            ++shortCuts;return;
        }
        ++total;orders.insert(j);
        action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(changed==70&&evenCuts==12&&shortCuts==28&&checked==32&&total==220&&orders.size()==21);
    cout<<"Six norm "<<changed<<" "<<evenCuts<<" "<<shortCuts<<" "
        <<checked<<" "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_SIXNORM_EXTRA
int main(){wide::init();energy1791::read();sixnorm1791::run([](auto&&...){});}
#endif
