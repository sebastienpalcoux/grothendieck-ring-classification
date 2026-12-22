// Three half masses at 8, 60 and 120. C++17 with assertions enabled.
// Reads the file of octmultimixed, restricted within this calculation.
#define OCTMULTIMIXED_INCLUDE
#include "octmultimixed.cc"
namespace quarter120::many::triple{
struct GrData{
    int m=0,n=0,s=0,k=0,c=0;
    bool operator<(const GrData&y)const{return tie(m,n,s,k,c)<tie(y.m,y.n,y.s,y.k,y.c);}
};
// Allowed masks, signatures and contact codes for a group of length s.
struct Sublist{
    Basis E;
    map<array<int,3>,vector<GrData>> lists;
    Sublist(const Basis&e):E(e){}
    const vector<GrData>& get(int n,int mask,int s){
        auto[i,add]=lists.try_emplace({n,mask,s});
        if(!add)return i->second;
        set<GrData> out;
        int l=__builtin_ctz(mask);
        for(int d=1;d<256;d+=2){
           if(s*__builtin_popcount(d)!=8)continue;
           bool group=true;
           for(int g=0;g<8;g++)if(d>>g&1)
              for(int h=0;h<8;h++)if((d>>h&1)&&!(d>>(h^g)&1))group=false;
           if(!group)continue;
           int m=0;
           for(int k=1;k<8;k++){
              bool ok=true;
              for(int g=0;g<8;g++)if((d>>g&1)&&sign(l^k,g)<0)ok=false;
              if(ok)m|=1<<k;
           }
           if((mask&m)!=mask)continue;
           for(auto[z,k]:op(E,m,n).zs){
              int c=colour(z,n).code;
              assert(k>=1&&k<=7);
              out.insert({m,n,s,k,(c==163||c==165)?c:0});
           }
        }
        return i->second=vector<GrData>(out.begin(),out.end());
    }
};
// The groups compatible with a row orbit, and a lower bound on
// the cost forced by its real signature. Number modes in binary.
int needed(const RowMany&y){
    int mask=0;
    for(int k=0;k<7;k++)if(y.mask>>k&1)mask|=1<<indices[k];
    return mask;
}
struct Real{
    // Floors of 10^6 c_i from the first coordinate lemma.
    static constexpr int C[8]={0,0,471404,408248,447213,258198,316227,182574};
    static void check(){
        constexpr int den[8]={0,0,9,6,5,15,10,30};
        for(int i=2;i<=7;i++){
            long long a=C[i],b=(i==2?2:1)*1000000000000LL;
            assert(a*a*den[i]<=b&&(a+1)*(a+1)*den[i]>b);
        }
    }
    static bool possible(const RowMany&y,int k,int s){
        assert(k>=1&&k<=7);
        if(k==1)return true;
        F w{};w[2]=abs(2*y.x[2]-y.u[2]);w[5]=y.u[5];w[7]=y.u[7];
        for(int j:{2,5,7})assert(w[j]>=0&&w[j]<=512);
        // Test |a_k| >= |a_j|, and for k=2,5,7 their eligible sums.
        for(int t=1;t<8;t++){
            if(k!=2&&k!=5&&k!=7&&__builtin_popcount(t)>1)continue;
            int gap=-w[k]*(C[k]+1),cost=C[k]+1;
            for(int j=0;j<3;j++)if(t>>j&1){
                constexpr int active[]={2,5,7};
                int l=active[j];
                if(l==k){gap=0;break;}
                gap+=w[l]*C[l];cost+=C[l]+1;
            }
            if(gap>0&&1LL*s*gap*gap>=8LL*933*256*256*cost)return false;
        }
        return true;
    }
};
struct StateThree{
    int U=0,X=0;
    array<unsigned,8> bits{};
    array<int,8> sum{};
    StateThree(){bits.fill(1);}
    bool add(const RowMany&y,int s,int k,bool miss){
        if(miss){
            int u=y.u[2]/32;
            U+=s*u*u;
            X+=s*y.x[2]*y.x[2];
            if(U>=24||X>=1536)return false;
        }
        int a=s*(y.u[k]/32);
        assert(a<=32&&sum[k]+a<=32);
        if(a<32)bits[k]|=bits[k]<<a;
        sum[k]+=a;
        return true;
    }
    bool indicator()const{
        for(int k:{2,5,7})if((sum[k]&1)||!(bits[k]>>(sum[k]/2)&1))return false;
        return true;
    }
};
struct Witness:Exact<32>{
   Sublist& sub;
   set<int> codes;
   vector<pair<int,int>> groups;
   int sets=0,pass=0;
   long long work=0,full=0;
   Witness(const Many&t,Sublist&sub):Exact<32>(t,8),sub(sub){
        for(auto [z,k]:op(sub.E,255,2).zs){
           int cd=colour(z,2).code;assert(cd==163||cd==165);
           codes.insert(cd);
        }
        for(auto [z,k]:op(sub.E,254,2).zs){
           int cd=colour(z,2).code;assert(cd!=163&&cd!=165);
        }
   }
   void solve(int beta,const StateThree&a,int i=0,int rem=0,int first=0){
       ++work;
       if(i==int(groups.size())){
           ++full;
           if(a.indicator())++pass;
           return;
       }
       int j=groups[i].first;
       if(!rem)rem=groups[i].second;
       auto&y=t.rows[j];
       for(int s=y.size;s<=min(8,rem);s*=2){
           auto& v=sub.get(y.n,needed(y),s);
           assert(v.size()<=1000);
           for(int l=0;l<int(v.size());l++){
              int z=s*1000+l;
              if(z<first)continue;
              auto g=v[l];StateThree b=a;
              if(!b.add(y,s,g.k,g.c!=beta))continue;
              if(!Real::possible(y,g.k,s))continue;
              if(s==rem)solve(beta,b,i+1);
              else solve(beta,b,i,rem-s,z);
           }
       }
   }
   void finish(const State&a)override{
       ++nfit;
       map<int,int>w;
       for(int j:choices)w[j]+=t.rows[j].size;
       int U=0,X=0;
       for(auto[j,n]:w){
           auto&y=t.rows[j];
           if(y.n==2){
               int u=y.u[2]/32;
               U+=n*u*u;X+=n*y.x[2]*y.x[2];
           }
       }
       if(U>=24||X>=1536)return;
       ++sets;
       if(!row())return;
       ++feasible;
       for(auto[j,n]:w){
          auto&y=t.rows[j];assert(y.n==2||y.n==6||(y.n==10&&n<=4));
       }
       groups.assign(w.begin(),w.end());
       for(int b:codes)solve(b,{});
   }
};
void verify(istream&in){
    Real::check();
    prepare();six120::C.init();Vac v(32,Basis{},Gram(32,Basis{},{}),3);
    Entry r;map<int,Modes>M;
    map<int,G23> matrices;
    auto O=basefour::orders(5,2);
    map<Basis,Sublist> tables;
    long long total=0,ix=0,count=0,nfit=0,sets=0,feasible=0,full=0;
    const int keys[]={40,41,42,43,44,45,46,47,48,49,50,51,52,55,59,62,66};
    const int profile[]={32,24,8,16,0,16,16,32,0,32,0,16,16,-16,32,8,-16};
    while(r.read(in)){
       ++total;
       if(!r.u[52])continue;
       ++ix;
       for(int i=0;i<17;i++)assert(r.u[keys[i]]==2048*profile[i]);
       assert(!r.u[25]&&!r.u[26]&&r.u[27]==32768);
       auto[it,f]=M.try_emplace(Modes(r.u).mask,r.u);auto&m=it->second;
       if(f)m.vectors();
       Stable S(r.u,2,v);Mat c=S.C;for(auto&z:c)z=z.divide(11);
       Pri P(m,c);P.search(P.h-1);
       FSpace H(5,S);assert(H.lambda()&&H.gamma());
       if(!matrices.count(r.id))matrices.emplace(r.id,common(O.at(r.id)));
       Many A(P,r.u,S,H,matrices.at(r.id),r.E);
       assert(A.calls<=A.L);
       Witness V(A,tables.try_emplace(r.E,r.E).first->second);
       V.cap=30000000;V.lim=10000000;V.rec(0);
       assert(V.calls<=V.lim&&V.trial<=V.cap&&V.pass==0);
       count+=A.rows.size();nfit+=V.nfit;sets+=V.sets;feasible+=V.feasible;full+=V.full;
    }
    assert(in.eof());
    cout<<"Input "<<total<<" "<<ix<<" "<<matrices.size()<<" "<<tables.size()<<endl;
    cout<<"Counts "<<count<<" "<<nfit<<" "<<sets<<" "<<feasible<<" "<<full<<endl;
}
}
#ifndef OCTMULTITHREEHALVES_INCLUDE
int main(int argc,char**argv){
    assert(argc==2);
    ifstream in(argv[1]);assert(in);
    quarter120::many::triple::verify(in);
}
#endif
