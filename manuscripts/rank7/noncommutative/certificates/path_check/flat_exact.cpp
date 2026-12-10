#include <gmpxx.h>
#include <array>
#include <vector>
#include <map>
#include <algorithm>
#include <iostream>
#include <cassert>
using std::array; using std::vector; using std::map; using std::pair;
struct E {array<mpz_class,4> x;};
using Lin=array<long,16>;
struct M {
  int n;
  vector<E> a;
  explicit M(int n_=0):n(n_),a(size_t(n_)*n_){}
  E& v(int i,int j){return a[size_t(i)*n+j];}
};
int next(){int t;if(!(std::cin>>t)) throw "truncated input";return t;}
bool zero(const E&x){for(auto &v:x.x)if(v!=0)return false;return true;}
void addscaled(E& dst, const E& val, const Lin& l){
  for(int j=0;j<4;j++){
    auto z=val.x[j].get_mpz_t(); if(mpz_sgn(z)==0)continue;
    for(int i=0;i<4;i++){long c=l[i*4+j];auto r=dst.x[i].get_mpz_t();
      if(c>0)mpz_addmul_ui(r,z,c);else if(c<0)mpz_submul_ui(r,z,-c);
    }
  }
}
using Groups=map<int,vector<int>>;
Groups groups(){Groups g;int m=next();while(m--){int k=next(),s=next();auto &v=g[k];while(s--)v.push_back(next());}return g;}
int main(){
  std::ios::sync_with_stdio(false);
  long den=next();int ns=next();vector<Lin> table(ns);for(auto &r:table)for(auto &v:r)v=next();
  for(int run=0;run<8;run++){
    int root=next(),ell=next();int nseed=next();
    map<pair<int,int>,M> mem;
    map<int,int> depth,parent;depth[root]=0;parent[root]=-1;
    for(int q=1;q<=nseed;q++){int y=next();M t(1);t.v(0,0).x[0]=q;mem[{root,y}]=t;}
    int nsrc=next();long long nzcheck=0,mcheck=0;
    while(nsrc--){int s=next(),nt=next();
      assert(depth.count(s));int level=depth[s];
      while(nt--){int z=next(),n=next();Groups src=groups(),dst=groups();
        M f(n);
        for(auto &[y,inds]:src){auto it=mem.find({s,y});if(it==mem.end())continue;
          auto &b=it->second;assert(b.n==(int)inds.size());
          for(int i=0;i<b.n;i++)for(int j=0;j<b.n;j++)f.v(inds[i],inds[j])=b.v(i,j);
        }
        for(int j=0;j<ell;j++){int k=next();M right(n),newf(n);
          vector<array<int,4>> op(k);
          for(auto &r:op){for(auto &w:r)w=next();auto [a,b,u,v]=r;
            for(int i=0;i<n;i++)addscaled(right.v(i,b),f.v(i,a),table[u]);
          }
          for(auto [a,b,u,v]:op)for(int i=0;i<n;i++)addscaled(newf.v(b,i),right.v(a,i),table[v]);
          std::swap(f,newf);
        }
        vector<int> tags(n,-1);for(auto &[v,ix]:dst)for(int i:ix)tags[i]=v;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(tags[i]!=tags[j]){
          if(!zero(f.v(i,j))){std::cerr<<"nonzero off-block "<<root<<" "<<ell<<" "<<s<<" "<<z<<" "<<i<<" "<<j<<"\n";return 1;}nzcheck++;
        }
        for(auto &[v,ix]:dst){
          if(!depth.count(v)){depth[v]=level+1;parent[v]=s;}
          auto key=std::make_pair(v,z);
          if(parent[v]==s){assert(!mem.count(key));M block(ix.size());
            for(int i=0;i<block.n;i++)for(int j=0;j<block.n;j++)block.v(i,j)=std::move(f.v(ix[i],ix[j]));
            mem.emplace(key,std::move(block));
          }else{
            int steps=2*ell*(level+1-depth[v]);assert(steps>=0);mpz_class scale;mpz_ui_pow_ui(scale.get_mpz_t(),den,steps);
            auto it=mem.find(key);
            for(size_t i=0;i<ix.size();i++)for(size_t j=0;j<ix.size();j++){
              E &val=f.v(ix[i],ix[j]);
              if(it==mem.end()){assert(v==root);if(!zero(val))return 2;}
              else{assert(it->second.n==(int)ix.size());
                for(int h=0;h<4;h++)if(val.x[h]!=scale*it->second.v(i,j).x[h]){std::cerr<<"holonomy "<<root<<" "<<ell<<" "<<s<<" "<<z<<" "<<v<<" "<<i<<" "<<j<<"\n";return 3;}
              }mcheck++;
            }
          }
        }
      }
    }
    std::cout<<root<<" "<<ell<<" "<<nzcheck<<" "<<mcheck<<std::endl;
  }
}
