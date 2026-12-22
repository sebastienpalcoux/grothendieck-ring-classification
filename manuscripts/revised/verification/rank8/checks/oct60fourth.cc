// In class 1791, the regular orbit on the last dyadic column.
#define OCT60_FIFTHCONTACT_EXTRA
#include "oct60fifthcontact.cc"
namespace fourth1791 {
using namespace gg;
using Row=Vec<12>;
using List=vector<Row>;
using W4=Vec<4>;
using Frequencies=map<Row,int>;
int sign(int j){return j&1?-1:1;}
Row translate(Row r,int g){
    Row t{};
    for(int i=0;i<4;i++){
        int j=(i+4-g/2)%4;
        t[i]=r[j];t[4+i]=sign(g)*r[4+j];t[8+i]=sign(g)*r[8+j];
    }
    for(int v:t)if(v){
        if(v<0)for(int&x:t)x=-x;
        break;
    }
    return t;
}
List orbit(Row r){
    set<Row> a;
    for(int g=0;g<8;g++)a.insert(translate(r,g));
    return {a.begin(),a.end()};
}
Row base(const Orbit&p){
    Row r{};
    for(int i=0;i<4;i++){
        r[i]=p.rows[0][2*i].a;r[4+i]=p.rows[0][2*i].b;
    }
    List a=orbit(r);assert(a.size()==p.rows.size());
    return a.front();
}
struct Catalog{
    set<List> all;
    void init(const Regular&w,const span1791::Phases&p){
        vector<vector<const Orbit*>> options;
        assert(fiveorbit1791::classes5(w,p,true,0,&options)==272);
        auto q=p;
        swap(q[0],q[1]);
        vector<vector<const Orbit*>> minus;
        assert(fiveorbit1791::classes5(w,q,true,0,&minus)==272);
        for(auto&l:minus){
            vector<const Orbit*> active;
            for(auto t:l)if(t->cost[1])active.push_back(t);
            if(fiveorbit1791::shape(active))continue;
            for(auto t:l)for(auto&r:t->rows)
                assert(r[0].a*r[4].a==0);
        }
        const auto& sh=p[0];
        for(auto&l:options){
            bool pass=true;List u;D5 rem=sh.cost;
            for(auto q:l){
                if(q->cost[1]&&q->rows.size()!=8)pass=false;
                u.push_back(base(*q));rem=minus5(rem,q->cost);
            }
            if(!pass)continue;
            assert(rem[0]==0&&rem[1]==0);
            Row t={4,-4,-4,4,-1,-1,-1,-1};
            if(count(u.begin(),u.end(),t)){
                assert(orbit(t).size()==4);
                assert(count(u.begin(),u.end(),t)==1);
                for(auto&r:u)if(r!=t)
                    assert(r[0]*r[2]==0&&r[1]*r[3]==0);
                continue;
            }
            auto fill=[&](auto&&self,D5 cap,int i)->void{
                if(cap==D5{}){
                    auto v=u;sort(v.begin(),v.end());all.insert(v);return;
                }
                for(int j=i;j<int(sh.rows.size());j++){
                    auto q=sh.rows[j];
                    if(!below(q->cost,cap))continue;
                    u.push_back(base(*q));self(self,minus5(cap,q->cost),j);u.pop_back();
                }
            };
            fill(fill,rem,0);
        }
    }
};
Ga val(const Row&r,int g){return {r[g/2],sign(g)*r[4+g/2]};}
constexpr int dtest=7;
using Mat=array<Ga,dtest>;
struct Trial {
    int cost=0;
    int norm=0;
    W4 corr{},gram{};
    List rows;
    array<Mat,4> test{};
    void add(const Row&r){
        rows.push_back(r);
        auto a=r[8];
        norm+=a*a;
        if(!a)return;
        auto c=val(r,0);Mat m{};
        for(int j=0;j<dtest;j++)m[j]=gg::ratio(val(r,j+1),c).red(64);
        for(int i=0;i<4;i++){
            int t=a*r[i+8];
            corr[i]+=a*r[i+4];gram[i]+=t;
            if(t)for(int j=0;j<dtest;j++)test[i][j]=test[i][j]+m[j]*t;
        }
    }
    void plus(const Trial&x,int s){
        norm+=s*x.norm;
        for(int i=0;i<4;i++){
            corr[i]+=s*x.corr[i];gram[i]+=s*x.gram[i];
            for(int j=0;j<dtest;j++)test[i][j]=test[i][j]+x.test[i][j]*s;
        }
    }
    int check()const{
        if(corr!=W4{8,8,8,8}||gram!=W4{32,0,0,0})return 0;
        for(int i=0;i<4;i++)for(int j=0;j<dtest;j++){
            Ga b=test[i][j];
            if(i==0)b=b+Ga{32,0};
            if(!b.zero(64))return 1;
        }
        return 2;
    }
};
struct Histogram {
    int raw=0,cut=0,hit=0,miss=0;
};
struct Search{
    map<Row,vector<Trial>> trials;
    void make(Row r){
        int m=int(orbit(r).size());
        auto&v=trials[r];
        int a=r[4]+r[5]+r[6]+r[7];
        for(int j=-5;j<=5;j++)for(int k=-5;k<=5;k++)for(int l=-5;l<=5;l++){
            int b=a-j-k-l;
            if(abs(b)>5)continue;
            auto n=j*j+k*k+l*l+b*b;
            if(n*m>128)continue;

            Row y=r;y[8]=j;y[9]=k;y[10]=l;y[11]=b;
            auto w=orbit(y);
            if(w[0]!=y||w.size()*n>128)continue;
            Trial q;q.cost=w.size()/m;
            for(auto&x:w)q.add(x);
            assert(q.norm*4==int(w.size())*n);
            v.push_back(q);
        }
        sort(v.begin(),v.end(),[](auto&a,auto&b){return a.norm<b.norm;});
    }
    bool good(const vector<const Trial*>&active){
        const Trial* t=nullptr;
        for(auto u:active)if(u->norm){
            if(t)return false;
            t=u;
        }
        if(!t||t->rows.size()!=8)return false;
        Row q=t->rows[0];
        if(!(val(q,0).norm()&1))return false;
        if(abs(q[4])!=1)return false;
        for(int i=1;i<4;i++)if(q[4]!=q[4+i])return false;
        W4 g{};
        for(int i=0;i<4;i++)g[i]=q[8+i]*q[4];
        sort(g.begin(),g.end());
        return (g==W4{-2,2,2,2}||g==W4{0,0,0,4});
    }
    Histogram process(List L){
        Histogram h;
        Frequencies f;
        for(auto r:L){f[r]++;if(!trials.count(r))make(r);}
        using Group=pair<int,const vector<Trial>*>;
        vector<Group> u;
        for(auto&[r,n]:f)u.push_back({n,&trials.at(r)});
        sort(u.begin(),u.end(),[](auto&a,auto&b){return a.second->size()<b.second->size();});
        vector<int> need(u.size()+1);
        for(int i=int(u.size())-1;i>=0;i--){
            auto&v=*u[i].second;
            if(v.empty())return h;
            need[i]=need[i+1]+v[0].norm;
        }
        vector<const Trial*> active;
        Trial q;
        auto rec=[&](auto&&self,int i,int n,int j)->void{
            if(!n){
                if(++i==int(u.size())){
                    if(q.norm!=32)return;
                    h.raw++;
                    int b=q.check();if(!b)return;h.cut++;
                    if(b==2){
                        h.hit++;
                        if(!good(active))h.miss++;
                    }
                    return;
                }
                n=u[i].first;j=0;
            }
            auto&v=*u[i].second;
            int bound=32-q.norm-need[i+1];
            for(int k=j;k<int(v.size())&&v[k].norm<=bound;k++){
                const auto&t=v[k];if(t.cost>n)continue;
                active.push_back(&t);q.plus(t,1);self(self,i,n-t.cost,k);q.plus(t,-1);active.pop_back();
            }
        };
        rec(rec,0,u[0].first,0);
        return h;
    }
};
namespace ts=twosupport1791;
using gain::reduce;
using gain::div;
F odd(F z){
    for(int i=0;i<8;i+=2)z[i]=0;
    return z;
}
F moment(F z,bool exceptional){
    F v=expand(z,G[2])*inverse(z);
    F a{};
    auto indices=exceptional?W4{0,1,2,3}:W4{2,3,6,7};
    for(int k:indices)a=a+expand(v,G[k]);
    return reduce(a,16);
}
void global(const Basis&A,const vector<F>&Q){
    Basis B=gain::sum_order(A);
    set<F> q;
    for(const auto&z:Q){
        assert(moment(z,false)==mon(0,12));
        q.insert(ts::projective(odd(z),8));
    }
    int count=0;
    F basis[4];
    for(int k=0;k<4;k++)basis[k]=s*powr(gain::Y,k);
    for(int c=0;c<65536;c++){
        F z{};
        for(int k=0;k<4;k++)z=z+((c>>(4*k))&15)*basis[k];
        z=reduce(z,16);
        if(residue(z)!=one||ts::projective(z,16)!=z||!::test(B,z,32))continue;
        if(ts::classes16(z).empty())continue;
        assert(moment(z,true)==mon(0,4));++count;
    }
    vector<F>L;
    for(int i=0;i<8;i++)L.push_back(mon(i));
    gain::restrict_to(L,B,32);
    for(int i=0;i<8;i++)L.push_back(mon(i,16));
    Basis D=hnf(L);
    Vec<2> hit{};
    auto visit=[&](auto&&self,int i,F z)->void{
        if(i<8){
            for(int j=0;j<16;j+=D[i][i],z=z+D[i])self(self,i+1,z);
            return;
        }
        z=reduce(z,16);
        if(residue(z)!=one||ts::projective(z,16)!=z||rem(pairing(z,one),32))return;
        F y=odd(z),t{};
        for(int g:{0,2,4,6})t=t+expand(y,G[g]);
        for(int&v:t){assert(!(v&1));v/=2;}
        F R[2]={y,t-y};
        for(int k=0;k<2;k++){
            if(div(R[k],2)||!q.count(ts::projective(R[k],8)))continue;
            for(auto h:ts::classes16(z)){
                hit[k]++;assert(h.code==263&&h.mode==2);
            }
        }
    };
    visit(visit,0,{});
    assert(Q.size()==1024&&q.size()==4&&count==64&&hit[0]==1024&&hit[1]==1024);
    cout<<"Column residues "<<Q.size()<<" "<<q.size()<<" "<<count<<" "<<hit[0]<<" "<<hit[1]<<endl;
}

template<class Action>void run(Action action){
    int total=0,cut=0;
    set<int> orders;
    set<List> catalogs;
    const energy1791::Key match={32,32,16,16,16,16,0,32,32,0,0,0};
    fifthcontact1791::run([&](int j,const Basis&H,const Z&z,int mask,
            transfer::Evaluator&e,wjoint::Vacuum&v,span1791::Phases&p,bool miss,int signs){
        if(energy1791::profile(z)==match){
            assert(j==33&&abs(z[R+2])==P/4&&!z[R+3]&&!z[R+4]);
            if(!cut)global(H,v.q);
            Catalog c;c.init(e.w,p);
            if(!cut)catalogs=c.all;
            assert(catalogs==c.all);
            ++cut;return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(catalogs.size()==8&&cut==8&&total==450);
    Search search;
    Histogram t;
    for(auto&l:catalogs){
        auto h=search.process(l);
        assert(!h.miss);
        t.raw+=h.raw;t.cut+=h.cut;t.hit+=h.hit;
    }
    assert(t.raw==6119594&&t.cut==11635&&t.hit==24);
    cout<<"Column orbits "<<t.raw<<" "<<t.cut<<" "<<t.hit<<endl;
    cout<<"Fourth total "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_FOURTH_EXTRA
int main(){wide::init();energy1791::read();fourth1791::run([](auto&&...){});}
#endif
