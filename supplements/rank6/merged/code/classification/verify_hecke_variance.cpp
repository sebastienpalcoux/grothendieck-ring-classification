#include <array>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <cassert>
#include <cstdlib>
using namespace std;
using ll=long long;
using I=__int128_t;
using Vec=array<int,12>;
struct Piece {Vec base; vector<Vec> diff;};
Vec minusv(Vec a,const Vec &b){for(int j=0;j<12;j++) a[j]-=b[j];return a;}
int K;
ll maxscore=0,hits=0;
array<vector<Vec>,3> verts;
array<array<vector<Piece>,3>,3> faces;
int lowp=-6,hip=7,lowv=-48,hiv=48;
void check(const Vec &base,const Vec *a,const Vec *b,ll x,ll y,ll den) {
    ++hits;
    ll score=0;
    for(int i=1;i<6;i++){
        I p=(I)base[i]*den+(a?(I)x*(*a)[i]:0)+(b?(I)y*(*b)[i]:0);
        I w=(I)base[i+6]*den+(a?(I)x*(*a)[i+6]:0)+(b?(I)y*(*b)[i+6]:0);
        I d=(I)K*den;
        if(10*p<d || 20*w>11*d || 20*w < -11*d){cerr<<"coordinate bound failed\n";exit(1);}
        // Signed margins control the five conjugates of the indicator sum.
        constexpr int lower[6]={0,102,22,78,23,33};
        constexpr int upper[6]={0,336,165,172,168,129};
        if(100*w<lower[i]*p || 100*w>upper[i]*p){cerr<<"conjugate bound failed\n";exit(1);}
        I bot=p*d;
        score+=(ll)((w*w*10000+bot-1)/bot);
    }
    maxscore=max(maxscore,score);
    if(score>19735){cerr<<"variance bound failed "<<score<<"\n";exit(1);}
}
void solve(const Piece &p,const Piece &q,const Piece &r,int dims){
    const Vec *a=nullptr,*b=nullptr;bool triangle=false;
    int basep=K/6+p.base[0]+q.base[0]+r.base[0],basev=K/6+p.base[6]+q.base[6]+r.base[6];
    int minp=basep,maxp=basep,minv=basev,maxv=basev;
    for(const Piece* t:{&p,&q,&r}){
      if(t->diff.size()==2)triangle=true;
      for(const auto& k:t->diff){if(!a)a=&k;else b=&k;
        minp+=min(0,k[0]);maxp+=max(0,k[0]);minv+=min(0,k[6]);maxv+=max(0,k[6]);}
    }
    if(maxp<lowp||minp>hip||maxv<lowv||minv>hiv)return;
    Vec base;for(int k=0;k<12;k++)base[k]=K/6+p.base[k]+q.base[k]+r.base[k];
    if(!dims){check(base,a,b,0,0,1);return;}
    if(dims==1){
      for(int k:{0,6}){
        int l=k?lowv:lowp,hi=k?hiv:hip;
        for(int v:{l,hi}){
          ll x=v-base[k],den=(*a)[k];if(den==0)continue;
          if(den<0){den=-den;x=-x;}
          if(x<0||x>den)continue;
          const int j=6-k;ll y=(ll)base[j]*den+x*(*a)[j];
          if(y<(j?lowv:lowp)*den||y>(j?hiv:hip)*den)continue;
          check(base,a,nullptr,x,0,den);
        }
      }
      return;
    }
    ll det=(ll)(*a)[0]*(*b)[6]-(ll)(*a)[6]*(*b)[0];if(!det)return;
    for(int pp:{lowp,hip})for(int vv:{lowv,hiv}){
        ll u=pp-basep,v=vv-basev;ll x=u*(*b)[6]-v*(*b)[0],y=(ll)(*a)[0]*v-(ll)(*a)[6]*u;
        ll d=det;if(d<0){d=-d;x=-x;y=-y;}
        if(x<0||x>d||y<0||y>d||(triangle&&x+y>d))continue;
        check(base,a,b,x,y,d);
    }
}
int main(int argc,char**argv){
    assert(argc==2);ifstream f(argv[1]);int n[3];f>>K>>n[0]>>n[1]>>n[2];
    assert(K==168000 && n[0]==6 && n[1]==120 && n[2]==120);
    for(int h=0;h<3;h++){
        verts[h].resize(n[h]);for(Vec& v:verts[h])for(int& y:v){f>>y;assert(abs(y)<=K/3);}
        auto compatible=[&](int i,int j){int l=n[h]/3;return i/l!=j/l || abs(i-j)==1 || abs(i-j)==l-1;};
        for(int i=0;i<n[h];i++){
            auto p=verts[h][i];faces[h][0].push_back({p,{}});
            for(int j=i+1;j<n[h];j++)if(compatible(i,j)){
              Vec a=minusv(verts[h][j],p);faces[h][1].push_back({p,{a}});
              for(int k=j+1;k<n[h];k++)if(h==0||(compatible(i,k)&&compatible(j,k)))
                faces[h][2].push_back({p,{a,minusv(verts[h][k],p)}});
            }
        }
    }
    for(int a=0;a<=2;a++)for(int b=0;b<=2-a;b++)for(int c=0;c<=2-a-b;c++){
        for(const Piece &p:faces[0][a])for(const Piece &q:faces[1][b])for(const Piece &r:faces[2][c])
            solve(p,q,r,a+b+c);
    }
    assert(hits==108181 && maxscore==19735);
    cout<<"Checked "<<hits<<" feasible intersections; upper variance in 1/10000 units: "<<maxscore<<"\n";
}
