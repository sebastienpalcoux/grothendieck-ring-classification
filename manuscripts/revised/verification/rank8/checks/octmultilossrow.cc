// Conductor five at order sixteen when H_5=0, allowing L_5>0.
// Included by the one-column and two- or three-mode tests.
#define OCTMULTILIFT_INCLUDE
#include "octmultilift.cc"

namespace lossrow120 {
using namespace section120;
// The seven x, z and u coordinates are in conductor order
// 12,60,8,40,24,120,5. Index 20 is u_5 at the fourth rotation.
struct RowSystem : edge120::System{

    void known(const array<int,17>&p){
        // p[1] is H_5. The unavailable mass L_5 is p[7].
        assert(!p[0]&&!p[1]&&!p[2]&&!((D-p[7]+p[9])&1));
        int b[]={p[12],p[13],p[3],p[5],p[4],p[6]};
        for(int i=0;i<6;i++)if(!b[i]){vanish(i+7);vanish(i+14);}
        if(!p[7])vanish(20);
        if(p[9]+p[7]==D){Row r{};r[20]=1;r[13]=U(-2);T.add(r);}
        if(p[9]==D)vanish(13);
        int t=(D-p[7]+p[9])/2;
        if(ll(D)*(t+p[8])==2LL*p[8]*p[8])vanish(6);
        // The two Gram equalities below require b_8 = 1/2.
        if(p[3]==D/2&&abs(p[10])==D/2){
            Row r{};r[16]=1;r[2]=U(-4*signum(p[10]));T.add(r);
        }
        if(p[3]==D/2&&abs(p[11])==D/2){
            Row r{};r[16]=1;r[9]=U(2*signum(p[11]));T.add(r);
        }
    }
    void parity(const Basis&A,const Basis&E){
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
        for(int d=0;d<=3;d++)for(int l=0;l<4;l++)for(auto b:D0){
            Row u{};
            for(int i=0;i<7;i++)for(int k=0;k<N;k++)
                u[k]+=K[d][l][i][k]*U(b[i])*(m/8);
            T.add(u);
        }
        static auto R=lens::highmaps();
        for(auto b:E)for(auto&L:R){
            Row u{};
            for(int i=0;i<8;i++)for(int k=0;k<7;k++)
                u[k]+=U(b[i])*U(L[i][k])*(m/256);
            T.add(u);
        }
        for(auto a:A)for(int h=0;h<8;h++){
            F b=residue(act(h,a),m),X[6][2]{};
            for(int j=0;j<=5;j++){
                for(int r=0;r<2;r++){
                    F v{};for(int i=0;i<8;i++)v=v+b[i]*R[r][i];
                    X[j][r]=residue(v,m);
                }
                b=residue(act(5,times2(b,b,m)),m);
            }
            for(int d=0;d<=5;d++)for(int l=0;l<(1<<max(0,d-1));l++)for(int r=0;r<2;r++){
                Row u{};
                for(int j=0;j<=min(d,3);j++){
                    int q=1<<max(j-1,0);
                    int s=(j<d&&(j==0||!(l&q)))?-1:1;
                    for(int i=0;i<7;i++)for(int k=0;k<N;k++)
                        u[k]+=K[j][l%q][i][k]*U(X[d-j][r][i])*q*U(s)*(32>>d);
                }
                T.add(u);
            }
        }
        T.reduce();
    }
};

}
