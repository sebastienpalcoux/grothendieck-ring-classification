// A fixed column at either negative sign of D' forces an impossible
// integral row. Signed lifts and masks of octmultipairtwoshift.
#define OCTMULTIPAIRTWOSHIFT_INCLUDE
#include "octmultipairtwoshift.cc"

namespace tworanks120{
using namespace twoshift120;
using four120::Z;
using four120::Mat;

struct RankTest{
    vector<F> rows;
    int l;
    void build(F&w,int j,int left,int total,int a,int b){
        if(j==8){
            if(!total&&a==8&&b==0)rows.push_back(w);
            return;
        }
        if(j==4&&a!=8)return;
        for(int c=-7;c<=7;c++)if(c*c<=left){
            w[j]=c;int d=c*sign(l^2,j&3);
            build(w,j+1,left-c*c,total+c,a+(j<4?d:0),b+(j<4?0:d));
        }
    }
    explicit RankTest(int mode):l(mode){
        F w{};build(w,0,56,0,0,0);
        assert(rows.size()==10029);
    }
    static void make(Mat&v,F x,int j,int h){
        auto q=local_row(x);
        for(int g=0;g<4;g++)
            v[g+j]=q[g^h].divide(1)*q[g].divide(1).inv();
    }
    void check(F x,F y,F z)const{
        Mat v[2];Z rhs[2]{};
        auto d=local_row(x);
        for(int i=0;i<2;i++){
            int h=i+1;
            for(int g=0;g<8;g++)
                rhs[i]=rhs[i]+d[g^h]*d[g].inv()*U(g<2?3:-1);
            make(v[i],y,0,h);make(v[i],z,4,h);
        }
        for(auto&w:rows){
            bool ok=true;
            for(int i=0;i<2&&ok;i++){
                Z t=rhs[i];
                for(int g=0;g<8;g++)t=t+v[i][g]*U(w[g]);
                ok=t.div(32);
            }
            assert(!ok);
        }
    }
};

// The two reduced fifteenth powers used at five.
int radical5(F z){
    auto p=second120::profile(z,0,false);assert(p);
    int m=p->first;
    assert(m==104||m==105);
    auto&t=six120::C.masks[m];
    F iz=normal(mul(z,t.inv,16),16);
    auto&u=six120::C.H.at(pack4(iz));assert(u.size()==1);
    F h=normalodd(prod(u.front().second,t.b),5);
    auto a=mododd(radical(h),5);
    for(int i=0;i<8;i++)assert((a[i]!=0)==(i==(m==104?6:4)));
    return m;
}
void run(char**argv){
    pairsieve120::init();auto L=catalog(argv[1]);auto O=basefour::orders(5,0);
    ifstream f(argv[2],ios::binary),g(argv[3],ios::binary);
    assert(f&&g);
    Signed a;Clip c;Universal U0;
    map<int,Global>I,J;map<F,Grid>T;map<int,Engine>C;
    map<F,map<Indices,PlanMix>> used;
    set<array<F,3>> seen;set<F> sections;
    int n=0,total=0;
    while(a.read(f)){
        int b=g.get();auto&r=L.at(a.pos-1);++n;
        assert(0<b&&b<=64);
        if(b==64)continue;
        assert(pairmask(r)==3&&(b&7)==2);++total;
        int e=c.tighten(r,a,other_label(3));F y{e,a.pos};
        auto&G=T.try_emplace(y,3,r,O.at(r.id),c.E[e]).first->second;
        auto K=matrix(r,a);
        auto&A=I.try_emplace(e,2,3,c.E[e],U0).first->second;
        auto&B=J.try_emplace(e,3,2,c.E[e],U0).first->second;
        auto key=Indices(G,K,a);auto it=used[y].find(key);
        if(it==used[y].end()){
            pairwhole120::Joint P(G,K,a,A,B);
            it=used[y].try_emplace(key,P.I,a.xy[G.k],P.left,K).first;
        }
        auto&Q=C.try_emplace(e,2,3,A).first->second;
        auto x=column(r,a);
        for(auto&[p,q]:it->second.opts){
            if(shape(p,q)!=2)continue;
            assert(p.size()==1&&q.size()==1);
            if(!Q.possible(p,q,Q.list({{},x})))continue;
            seen.insert({x,p[0].second,q[0].second});
            if(a.xy[10]==0){
               for(auto tag:{p[0].first,q[0].first})for(auto&z:Q.load(tag)){
                  auto t=residue(z.x[0],16);
                  auto c=second120::profile(t,0,false);assert(c);
                  if(c->first==104||c->first==105)sections.insert(t);
               }
            }
        }
    }
    assert(f.eof()&&g.get()==-1&&n==1506&&total==540);
    for(int l:{4,5}){
        RankTest R(l);
        for(auto&[x,y,z]:seen)R.check(x,y,z);
        cout<<"Rows "<<l<<" "<<R.rows.size()<<" "<<seen.size()<<endl;
    }
    map<int,int> cnt;
    for(auto z:sections)++cnt[radical5(z)];
    cout<<"Five "<<cnt[104]<<" "<<cnt[105]<<endl;
}
}
#ifndef OCTMULTIPAIRTWORANKS_INCLUDE
int main(int argc,char**argv){assert(argc==4);tworanks120::run(argv);}
#endif
