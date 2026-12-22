// Signed dimension rows at order sixteen in the field of conductor forty.
// Compile with C++17 and assertions, in the directory with octforty.cc.
#define OCTFORTY_CORE
#include "octforty.cc"

namespace Joint {
constexpr int mod=1024;
using Test=Row<40>;
struct Cell {
    int signs;
    Test a;
    Rows<40> steps;
};
// The four rows of 4V. The last two have e=1 and -i.
const F P={1,0,-1,0,-1,0,1,0}, Q={0,-1,0,1,0,1,0,-1};

struct Orbit {
    int k,s;        // signed stabilizer generator s, zero for trivial
    bool vacuum;
    F f;
    vector<Cell> cells;

    Test evaluate(F x)const{
        Test result{};
        int idx=0;
        auto write=[&](F z,int m){
            for(int a:z)result[idx++]=rem2(a*(mod/m),mod);
        };
        int l=abs(s);
        F t=vacuum?(-4)*x:F{};
        for(int g=0;g<8;g++){
            if(l&&plusG(g,l)<g)continue;
            t=t+f[negG(g)]*act(g,x);
        }
        write(t,mod);
        F inv=power(residue(quotient(x,k),16),95,16);
        for(int h:{1,4}){
            F v=mul(inv,residue(quotient(sub(act(h,x)),k),16),16);
            for(int i:{0,1}){
                F a{};
                for(int g=0;g<8;g++){
                    if(l&&plusG(g,l)<g)continue;
                    int b=f[negG(g)]*f[plusG(i,negG(g))];
                    a=a+b*act(g,v);
                }
                write(a,16);
            }
        }
        assert(idx==40);
        return result;
    }
    void split(F x,Basis B){
        int v=vpi(x),w=64,i=-1;
        for(int j=0;j<8;j++)if(vpi(B[j])<w)w=vpi(B[j]),i=j;
        if(w>k&&v!=k)return;
        if(w<k+8){
            F y=B[i];B[i]=sub(y+y);
            split(x,B);split(sub(x+y),B);
            return;
        }
        for(int g=1;g<8;g++)if(vpi(sub(act(g,x)-x))<=k)return;
        // k is even: removing rho^k preserves the real signs.
        auto& m=masks.at(proj(residue(quotient(x,k),4),4));
        assert(m.size()==1);
        int t=*m.begin();if((t==0)!=vacuum)return;
        if(s&&!pattern(1+(1<<abs(s)),s<0?1<<abs(s):0,t))return;
        Cell c{t,evaluate(x),{}};
        for(auto y:B)if(y!=F{}){
            auto d=evaluate(sub(x+y));
            for(int j=0;j<40;j++)d[j]=rem2(d[j]-c.a[j],mod);
            c.steps.push_back(d);
        }
        cells.push_back(c);
    }
    Orbit(Basis A,int k,int s,F f,bool vacuum=false):k(k),s(s),vacuum(vacuum),f(f){
        Rows<8> H;
        for(F b:A)for(int g=0;g<8;g++){
            F r{};
            for(int i=0;i<8;i++)
                r[i]=rem2((high/16)*pairing(basis[i],act(g,b)),high);
            H.push_back(r);
        }
        F x{};
        if(vacuum){
            for(F a:matrixker(H))if(tr(a)/16%2){
                x=scalec(a,invodd(tr(a)/16,high));break;
            }
            assert(rem2(tr(x),high)==16);
        }
        H.push_back({2,1});
        if(s)for(int i=0;i<8;i++){
            F b{};
            for(int j=0;j<8;j++)b[j]=autom[abs(s)][j][i]-(s<0?-1:1)*(i==j);
            H.push_back(b);
        }
        split(x,matrixker(H));
    }
};
bool possible(Test r,const Rows<40>& B){
    auto M=echelon(B,mod);
    for(int i=0;i<40;i++){
        int u=M[i][i];if(r[i]%u)return false;
        int c=r[i]/u;
        for(int h=i;h<40;h++)r[h]=rem2(r[h]-c*M[i][h],mod);
    }
    return true;
}
void run(int u,int t,vector<Orbit> orbits){
    int tests=0,kept=0;
    Rows<40> B;
    set<vector<int>> patterns;
    vector<int> pat;
    auto walk=[&](auto&& self,int i,Test r)->void{
        if(i==(int)orbits.size()){
            tests++;
            if(possible(r,B)){kept++;patterns.insert(pat);}
            return;
        }
        for(auto& y:orbits[i].cells){
            int n=B.size();
            B.insert(B.end(),y.steps.begin(),y.steps.end());
            pat.push_back(y.signs);
            Test b=r;for(int j=0;j<40;j++)b[j]=rem2(r[j]+y.a[j],mod);
            self(self,i+1,b);
            B.resize(n);pat.pop_back();
        }
    };
    walk(walk,0,{});
    set<vector<int>> expected;
    if(t==2&&u==105)expected={{0,90},{0,240}};
    if(t==3)expected={{0,170,102},{0,170,204}};
    assert(patterns==expected);
    cout<<"order "<<u<<" case "<<t<<" cells "<<tests<<" kept "<<kept<<endl;
}
void run(){
    prepare();masks=classes0(4);
    auto O=orders(2,4);
    for(int u:{105,229}){
        auto A=*next(O.begin(),u);
        Orbit I(A,2,0,4*one-P,true);
        run(u,1,{I,Orbit(A,2,0,P)});
        run(u,2,{I,Orbit(A,6,-4,P+Q)});
        run(u,3,{I,Orbit(A,6,6,P),Orbit(A,6,-2,Q)});
    }
}
}
int main(){Joint::run();}
