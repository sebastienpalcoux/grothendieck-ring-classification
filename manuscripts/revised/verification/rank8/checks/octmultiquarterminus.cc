// Negative indicator rows and the signature of type 1.
// C++17 with assertions. Projection catalog, frame and third records.
#define OCTMULTIQUARTERLINK_INCLUDE
#include "octmultiquarterlink.cc"
namespace quarterminus120 {
using namespace quarterlink120;
using quarterlink120::Input;
using quarterlink120::first;
using twins120::Banks;
using twins120::XList;
using twins120::Traits;
using twins120::Low;
using Row=edge120::System::Row;
using NS=twins120::Low;
struct Negative:NS{
    void half(const Basis&A){
        // Nonzero coefficient vectors of the rotations. The others vanish.
        Row K[4][4][7]{};
        for(int i=0;i<7;i++){
            K[0][0][i][i]=K[1][0][i][7+i]=1;
            if(i==6)K[2][0][i][20]=1;else if(i<2)K[2][1][i][14+i]=1;
            else if(i<6){
                K[3][1][i][14+i]=1;
                K[3][3][i][14+i]=i<4?U(-1):1;
            }
        }
        static auto R=lens::highmaps();
        for(auto a:A)for(int h=0;h<8;h++){
            F b=residue(act(h,a),m),X[4][2]{};
            for(int j=0;j<=3;j++){
                for(int r=0;r<2;r++){
                    F v{};for(int i=0;i<8;i++)v=v+b[i]*R[r][i];
                    X[j][r]=residue(v,m);
                }
                b=residue(act(5,times2(b,b,m)),m);
            }
            for(int d=0;d<=3;d++)for(int l=0;l<(1<<max(0,d-1));l++)for(int r=0;r<2;r++){
                Row u{};
                for(int j=0;j<=min(d,3);j++){
                    int q=1<<max(j-1,0);
                    int s=(j<d&&(j==0||!(l&q)))?-1:1;
                    for(int i=0;i<7;i++)for(int k=0;k<N;k++)
                        u[k]+=K[j][l%q][i][k]*U(X[d-j][r][i])*q*U(s)*(16>>d); // through eight, half the row
                }
                T.add(u);
            }
        }
        T.reduce();
    }
};

bool forced(const Low&u,int i,int bit){
   Row w{};w[i]=8192>>bit;
   auto T=u.T;return !T.add(w);
}
void run(const char*prefix,const char*frame,const char*third){
   Input A(prefix,frame,third);
   map<int,Negative> negative;
   map<int,bool> possible;
   int weak=0,strong=0,total=0,rows=0;
   for(int j=0;j<int(A.A.size());j++){
      auto&a=A.A[j];auto&r=A.L.at(a.pos-1);
      if(mass(r)[5]!=8)continue;
      int e=A.index(j,3);assert(e>=0);
      Traits t(r,a,3);
      auto[it,b]=negative.try_emplace(r.id);
      if(b)it->second.half(A.O.at(r.id));
      auto v=it->second;
      v.known(r.p);impose(v,t.b,a);
      auto u=A.system(e,j);t.tighten(u);
      if(t.X[0]||t.Y[0]){
         assert(forced(v,14,7)&&forced(u,14,6));
         ++strong;
      }else{
         assert(forced(v,14,6));
         ++weak;
      }
      for(int i=2;i<6;i++){v.vanish(7+i);u.vanish(7+i);}
      for(int i=2;i<6;i++)assert(forced(v,i+14,6));

      auto[key,fresh]=possible.try_emplace(e,false);
      if(fresh){
         Banks K(A.R.E[e]);
         F pi=power(rho,2,4);
         for(auto&w:K.get(254,0))if(w.k==1){
            F z=times2(w.z,2*phi-::one,4);
            bool ok=true;
            for(int h:{1,2,4})if(times2(z-act(h,z),pi,4)!=F{})ok=false;
            if(ok)key->second=true;
         }
      }
      if(!key->second)continue;
      ++total;
      assert(abs(t.X[0])==16);
      for(int m:{90,150})for(int i=2;i<6;i++)if(m>>label[i]&1){
         XList L(t,i);L.begin(u,m,4);
         for(auto&d:L.rows){
            if(d.n||first(d)!=i)continue;
            auto C=local_row(d.x);bool ok=true;
            for(int g=1;g<8;g++)
               if(PS::sval(C[g]-C[0]*U(sign(4,g)))<6)ok=false;
            if(!ok)continue;
            assert(abs(d.x[0])==16);
            ++rows;
         }
      }
   }
   cout<<"Negative rows "<<strong<<" "<<weak<<endl;
   cout<<"First rows "<<total<<" "<<rows<<endl;
}
}
#ifndef OCTMULTIQUARTERMINUS_INCLUDE
int main(int argc,char**argv){
    assert(argc==4);quarterminus120::run(argv[1],argv[2],argv[3]);
}
#endif
