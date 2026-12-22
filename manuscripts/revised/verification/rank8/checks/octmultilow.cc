// A common projection at q=32 in the multiquadratic case.
// Compile with assertions enabled, C++17, and run beside the data files.
#define OCTMULTIUPPER_INCLUDE
#include "octmultiupper.cc"

namespace low120 {
using namespace gp;
using namespace four120;
using FSpace=four120::Space;

// The order at q=32 containing the central dimensions.
// The same functional calculation as in octmultiupper.cc.
struct Central {
    Lattice T{pm};
    map<Basis,Lattice> H;
    Central(Basis b,int j){
       auto W=orbit_order(b);
       for(auto&v:W)v=2*v;
       auto A=strip(kernel(W,255),j);
       F z{};
       for(auto w:A)if(res(w)==1){z=w;break;}
       assert(z!=F{});
       z=power(residue(z,32),191,32);
       Lattice R(32);
       for(auto w:A)R.add(times2(w,z,32));
       T=raised(orth(R));
    }
    Lattice reduce(F top){
       auto m=cached(top);
       auto[it,k]=H.emplace(m.a,T);
       if(k)for(auto v:orth(m).a)it->second.add((pm/32)*v);
       return it->second;
    }
    Lattice ring(Stable&S,F top,int first){
       GTest g(S,top,first,4);
       for(auto v:reduce(top).a)g.H.add(v);
       auto A=g.parity(orth(g.H));
       Lattice R(32);
       for(auto w:A.a)R.add(w);
       assert(R.contains(::one));
       // Weakening by closure is safe, even if not needed.
       while(!RP::closed(R)){
           auto W=R.a;
           for(int i=0;i<8;i++)for(int k=0;k<=i;k++)
               R.add(times2(W[i],W[k],32));
       }
       return R;
    }
};
Lattice scale(const Lattice&A,F z,int q){
    assert(A.q>=q);
    Lattice H(q);
    for(auto x:A.a)H.add(times2(z,x,q));
    return H;
}
Basis dual(const Lattice&A){
   assert(A.q==32);
   Lattice I(32);
   for(auto x:A.a){
       F h{};for(int i=0;i<8;i++)h[i]=rem2(pairing(x,::basis[i]),32);
       I.add(h);
   }
   return probe::orth(I).a;
}
void impose(Eql&H,const Basis&E,int j){
    F r=j?prod(rho,rho) : ::one;
    for(auto x:E){
        RowU<33> f{};
        for(int i=0;i<8;i++)f[16+i]=(m0/32)*rem2(pairing(x,prod(r,basis[i])),32);
        H.add(f);
    }
}

// Additional phase Gram equations on a trace-dual lattice E.
// Pair Cw(E) with Cw(E) and the earlier integral columns on the order.
vector<VV> gram_rows(const Basis&B,const Basis&W,const Basis&E){
      if(W==E)return {};
      Tri<n> H(MM);
      Lattice y(32);for(auto&x:W)y.add(x);
      F R[8];for(int i=0;i<8;i++)R[i]=radical(E[i]);
      for(int l=0;l<12;l++){
          four120::Mask M;M.init(l);
          for(int i=0;i<8;i++){
            if(y.contains(E[i]))continue;
            for(int e=0;e<2;e++)for(auto x:e?B:E){
                F d=times2(x,x,MM),a=radical(x),b=radical(act(5,d)),c=radical(times2(d,d,MM));
                for(int t=0;t<(e?(l?2:4):1);t++){
                    G r{};
                    for(int h=0;h<8;h++)for(auto&z:M.g[h]){
                       if(z.a)continue;
                       int y=z.b;
                       U v=0;
                       if(t==0)v=y?0:4*a[h];
                       if(t==1)v=y==1?2*a[h]:y?0:-2*b[h];
                       if(t==2||t==3)v=y==t?2*a[h]:y==1?(t==2?-b[h]:b[h]):y?0:-c[h];
                       r[z.i]+=4u*U(z.m)*R[i][h]*rad[h]*v;
                    }
                    H.add(r);
                }
            }
          }
      }
      H.reduce();vector<VV> u;
      for(int i=0;i<n;i++)if(H.A[i][i]!=MM){VV v{};copy(H.A[i].begin(),H.A[i].end(),v.begin()+off);u.push_back(v);}
      return u;
   }
const int l4[7]={A(0),A(1),B(2),B(3),B(4),B(5),Nk(6)};
vector<int> slots(){
    vector<int>s={probe::one};
    for(int i:{0,6,1,2,4,3,5})s.push_back(l4[i]);
    append(s,{t,r,v,probe::x,probe::y,B(0),B(1),Nk(0),Nk(1),Mk(6)});
    for(int i:{0,4,3,1,5})s.push_back(probe::X(i));
    for(int i:{0,4,3,1,5})s.push_back(probe::Y(i));
    for(int i=0;i<sizev;i++)if(find(s.begin(),s.end(),i)==s.end())s.push_back(i);
    return s;
}
int which(int n){
    for(int i=0;i<7;i++)if(l4[i]==n)return i;
    assert(false);return -1;
}

// A prefix ends before the ten remaining signed coefficients.
// E is a lattice at modulus 32. For a full assignment X is
// (beta/rho^j)R at modulus 16 and E is recomputed on the full ring.
struct Prefix {
    int j,id;
    const Basis& b;
    const Vac& V;
    const Spec& u;
    const Basis& E;
    Odd& L;
    const Eql& H;
};
struct Assignment:Prefix {
    const Basis& X;
    Stable& S;
    FSpace& M;
    Eql& eq;
};
struct Visitor {
    virtual bool prefix(const Prefix&){return true;}
    virtual void visit(const Assignment&){}
    bool count_only=false;
    virtual ~Visitor()=default;
};

using Counts=array<long long,21>;
struct Refined:Mapped{
    Basis E;
    Lattice R;
    Eql H;
    Refined(const Mapped&M,const Basis&b,const Basis&W,const Basis&E,
            const Eql&H,const Project&p,const Lattice&R):Mapped(M),E(E),R(R),H(H){
        for(auto r:gram_rows(b,W,E))gram(r);
        // The two unramified coefficients of the column belong to
        // the trace dual of E.  The coordinates below are q*X_i.
        for(auto x:E)for(auto&V:p.H){
            VV v{};
            for(int k=0;k<8;k++){
                int a=rem2(pairing(x,V[k]),256);
                v[k==7?probe::one:probe::X(k)]=32*a;
            }
            add(v);
        }
        T.reduce();
    }
};
struct Search:Mapped {
    int j,id;
    const Basis& b;
    const Vac& V;
    Odd& L;
    const Bounds32& cost;
    Counts& c;
    Visitor& visitor;
    Basis W;
    Central center;
    Project project;
    Spec a{};
    Images X;
    F m{};
    map<F,bool> diag;
    map<int,bool> pre;
    vector<F> beta;
    map<Basis,vector<Refined>> bank;

    Search(int j,int id,const Basis& b,const Vac& V,Odd& L,
           const Bounds32&cost,Counts& c,Visitor& visitor,bool start=true)
      :Mapped(V,slots()),j(j),id(id),b(b),V(V),L(L),cost(cost),c(c),
       visitor(visitor),W(orbit_order(b)),center(b,j){
       for(int k=28;k<sizev;k++){VV z{};z[o[k]]=1;add(z);}
       auto K=top120::equations(b);
       for(auto v:K.a){
          VV u{};for(int i=0;i<7;i++)u[l4[i]]=32*v[label[i]];
          add(u);
       }
       T.reduce();a[probe::one]=D;
       if(D%step(0))return;
       set<F> seen;
       for(auto u:L.Z)if(L.affine(L.H,u)){
           F z=normal(u,16);
           if(seen.insert(z).second)beta.push_back(z);
       }
       if(start)rec(1,0);
    }
    Spec lift()const{
        auto u=a;
        for(int i=0;i<6;i++){
            u[A(i)]=D-a[A(i)]-a[B(i)];
            u[Ck(i)]=a[A(i)];
        }
        assert(!((D-a[t]+a[probe::v])&1));
        u[t]=(D-a[t]+a[probe::v])/2;
        u[Nk(6)]=D-2*a[t]+a[Nk(6)];
        u[Ck(6)]=a[Nk(6)];
        return u;
    }

    bool good(){
        int mask=0;
        for(int i=0;i<7;i++){
           int z=a[l4[i]];
           m[label[i]]=z/(D/16);
           if(z)mask|=1<<label[i];
           assert(!(z%(D/16)));
        }
        if(!(mask&204))return false;
        auto[it,h]=diag.try_emplace(m,false);
        if(h){
           if(X.empty())X=imi(b,j);
           it->second=top120::diag[mask].test(X,m);
        }
        return it->second;
    }
    bool initial_ok(){
        int key=0,span=1;
        for(int k=0;k<6;k++){
           if(!a[B(k)])key|=1<<k;
           else for(int i=0;i<8;i++)if(span>>i&1)span|=1<<(i^label[k]);
        }
        for(int i=0;i<8;i++)if(span>>i&1)span|=1<<(i^4);
        if(span!=255)return false;
        if(a[v]==D){key|=64;if(2*a[r]==-D)key|=128;}
        auto[it,h]=pre.try_emplace(key,false);
        if(h){
           auto y=lift();for(int i=0;i<6;i++)y[probe::X(i)]=y[Y(i)]=0;
           it->second=L.pass(y);
        }
        return it->second;
    }
    void rec(int k,int w){
        if(k==8){
           c[1]++;
           if(!good())return;
           c[2]++;
        }
        if(k==13&&!cost.ok(a,1,27))return;
        if(k==15){
           if(!initial_ok())return;
           c[3]++;
           if(!cost.ok(a,2))return;
           c[4]++;
        }
        if(k==18){c[5]++;restore();return;}
        int n=o[k],l=0,h=0,weight=0;
        int d=step(k),p=initial(a,k);if(p==MM)return;
        if(k<8){
           int i=which(n);
           weight=2<=i&&i<6?0:top120::cost[label[i]];
           h=weight?min(D,(173*D-w)/weight):D;
           if(i<6)h=min(h,D-1);
           if(d<D/16){assert(!p);d=D/16;}
        }else if(k==8){
           l=a[Nk(6)];h=l+(173*D-w)/top120::cost[4];
        }else if(k==9){h=min(D-1,D-a[t]);l=-(D-a[t])/2;}
        else if(k==10){h=D-a[t];l=max(2*a[r],-4*a[r])-h;}
        else if(k==11){h=D-a[B(2)];l=-h;}
        else if(k==12){h=a[B(2)];l=-h;}
        else if(k<=14)h=D-a[A(k-13)]-1;
        else if(k==15||k==16){h=2*a[A(k-15)];l=-h;}
        else {h=a[Nk(6)];l=-h;}
        for(int z=l+rem2(p-l,d);z<=h;z+=d){
           a[n]=z;rec(k+1,w+weight*z);
        }
        a[n]=0;
    }

    // Distinct projective lifts of beta R from precision 16 to 32.
    const vector<Refined>& expand(const Lattice&R){
        auto[it,fresh]=bank.try_emplace(R.a);
        auto&out=it->second;
        if(!fresh)return out;
        Lattice Q=R;
        vector<F> shifts(1);
        for(auto x:basis)if(Q.add(16*x)){
            auto old=shifts;
            for(auto y:old)shifts.push_back(y+16*x);
        }
        set<Basis> seen;
        F h=j?prod(rho,rho) : ::one;
        for(auto z:beta)for(auto y:shifts){
            F u=times2(h,times2(z,::one+y,32),32);
            auto A=scale(R,u,32);
            if(!seen.insert(A.a).second)continue;
            bool ok=true;
            for(int g=1;g<8;g++)if(!A.contains(act(g,u)))ok=false;
            if(!ok)continue;
            auto E=dual(A);
            Lattice Z(32);Z.a=E;
            for(auto x:W)if(!Z.contains(x))ok=false;
            if(!ok)continue;
            Eql H=L.H;
            impose(H,E,j);
            if(!L.ok(H))continue;
            out.emplace_back(*this,b,W,E,H,project,R);
        }
        return out;
    }
    void restore(){
        auto u=lift();
        Stable S(u,j,V);
        auto R=center.ring(S,m,2);
        auto&list=expand(R);
        if(list.empty())return;
        c[6]++;
        for(auto&x:list){
            bool ok=true;
            for(int k=0;k<18;k++)
                if(x.initial(a,k)!=rem2(a[o[k]],x.step(k))){ok=false;break;}
            if(!ok)continue;
            c[7]++;
            Prefix P{j,id,b,V,u,x.E,L,x.H};
            if(visitor.prefix(P))signed_rows(18,x);
        }
    }

    void signed_rows(int k,const Refined&x){
        if(k==23)c[8]++;
        if(k==28){
            c[9]++;
            if(visitor.count_only)return;
            auto u=lift();
            Eql H=x.H;L.add(H,u);
            if(!L.ok(H))return;
            c[10]++;
            Stable S(u,j,V);
            if(S.run(5,true))return;
            c[11]++;
            finish(u,x,S,H);return;
        }
        int n=o[k],i=n-(k<23?probe::X(0):Y(0));
        int h=k<23?D-a[A(i)]-a[B(i)]:a[B(i)],l=-h;
        int d=x.step(k),p=x.initial(a,k);
        if(p==MM)return;
        for(int z=l+rem2(p-l,d);z<=h;z+=d){
             a[n]=z;signed_rows(k+1,x);
        }
        a[n]=0;
    }

    void finish(const Spec&u,const Refined&x,Stable&S,Eql&H){
        auto R=center.ring(S,m,0);
        bool nested=true;
        for(auto w:R.a)if(!x.R.contains(w))nested=false;
        if(!nested){
            auto B=orth(R);
            for(auto w:orth(x.R).a)B.add(w);
            R=orth(B);
        }
        F z=project.get(u,0),h=project.get(u,1);
        assert(res(j?divide(divide(z)):z)==1);
        auto A=scale(R,z,32);
        if(!A.contains(h))return;
        for(int g=1;g<8;g++)if(!A.contains(act(g,z)))return;
        auto E=dual(A);
        Lattice Z(32);Z.a=E;
        for(auto w:x.E)if(!Z.contains(w))return;
        impose(H,E,j);
        if(!L.ok(H))return;
        c[12]++;
        if(E!=x.E){
            for(auto&r:gram_rows(b,W,E)){
                U y=0;for(int i=0;i<sizev;i++)y+=r[i]*u[i];
                if(y&(MM-1))return;
            }
        }
        c[13]++;
        FSpace M(5,S);
        if(!M.lambda()||!M.gamma())return;
        c[14]++;
        M.beta(H);if(!L.ok(H))return;
        c[15]++;
        auto X=scale(R,j?divide(divide(z)):z,16);
        visitor.visit({{j,id,b,V,u,E,L,x.H},X.a,S,M,H});
    }
};

void init(){
    prepare();next120::cuts("octmultinext.txt");six120::C.init();top120::setup();
}
void order(int j,int id,const Basis&b,const Bounds32&cost,Counts&c,Visitor&visitor){
    Odd L(5,j,b);
    if(!L.ok(L.H))return;
    c[0]++;
    Gram G(32,b,basefour::equations(32,j,b));
    Vac V(32,b,G,3,1<<23);
    lens::last(V,b,5,true);
    Search s(j,id,b,V,L,cost,c,visitor);
}
void run(int j,const vector<Basis>&O,const Bounds32&cost,Counts&c,Visitor&visitor){
    for(int id=0;id<int(O.size());id++)order(j,id,O[id],cost,c,visitor);
}

// A projection record stores the first seventeen variables and the
// trace-dual basis.  The two counts are for the unsigned prefix alone.
// A consumer may regenerate selected prefixes without storing any
// signed choices.  Such a consumer uses the records of this computation.
struct LowRecord {
    int id=-1;
    ll nx=0,ny=0;
    array<int,17> p{};
    Basis E{};
    void write(ostream&out)const{
        out<<id<<" "<<nx<<" "<<ny;
        for(int v:p)out<<" "<<v;
        for(auto&w:E)for(int v:w)out<<" "<<v;
        out<<"\n";
    }
    bool read(istream&f){
        if(!(f>>id))return false;
        assert(f>>nx>>ny);
        for(auto&u:p)assert(f>>u);
        for(auto&w:E)for(int&u:w)assert(f>>u);
        return true;
    }
    void set(const Prefix&P){
        id=P.id;E=P.E;
        auto u=P.u;
        for(int i=0;i<6;i++)u[A(i)]=D-u[A(i)]-u[B(i)];
        u[t]=D-2*u[t]+u[v];u[Nk(6)]=u[Ck(6)];
        auto o=slots();for(int i=1;i<18;i++)p[i-1]=u[o[i]];
    }
};
struct Projected:Visitor{
    Counts& c;
    vector<LowRecord> rows;
    LowRecord r;
    explicit Projected(Counts&c):c(c){count_only=true;}
    void flush(){
        if(r.id<0)return;
        r.nx=c[8]-r.nx;r.ny=c[9]-r.ny;
        rows.push_back(r);r.id=-1;
    }
    bool prefix(const Prefix&P)override{
        flush();r.set(P);r.nx=c[8];r.ny=c[9];
        return true;
    }
};
void replay(int j,const Basis&b,const vector<LowRecord>&rows,const Bounds32&cost,
            Counts&c,Visitor&visitor){
    if(rows.empty())return;
    int id=rows.front().id;
    Odd L(5,j,b);assert(L.ok(L.H));
    Gram G(32,b,basefour::equations(32,j,b));
    Vac V(32,b,G,3,1<<23);lens::last(V,b,5,true);
    Search s(j,id,b,V,L,cost,c,visitor,false);
    for(auto&r:rows){
        assert(id==r.id);
        for(int k=1;k<18;k++)s.a[s.o[k]]=r.p[k-1];
        assert(s.good());
        auto u=s.lift();
        Stable S(u,j,V);
        auto R=s.center.ring(S,s.m,2);
        int matches=0;
        for(auto&x:s.expand(R))if(x.E==r.E){
            matches++;
            for(int k=0;k<18;k++)assert(x.initial(s.a,k)==rem2(s.a[s.o[k]],x.step(k)));
            if(visitor.prefix({j,id,b,V,u,r.E,L,x.H})){
                auto a=c[8],b=c[9];
                s.signed_rows(18,x);
                assert(r.nx==c[8]-a&&r.ny==c[9]-b);
            }
        }
        assert(matches==1);
    }
}
void project(int j,ostream*file=nullptr){
    auto O=basefour::orders(5,j);
    Bounds32 cost;addweights(cost);
    Counts c{};Projected P(c);
    run(j,O,cost,c,P);P.flush();
    assert(ll(P.rows.size())==c[7]);
    ll n=0;
    for(auto&r:P.rows){
        if(r.ny)n++;
        if(file)r.write(*file);
    }
    if(file)assert(*file);
    cout<<"Projection "<<j<<" "<<O.size();
    for(int i=0;i<10;i++)cout<<" "<<c[i];
    cout<<" "<<n<<endl;
}
}
#ifndef OCTMULTILOW_INCLUDE
int main(int argc,char**argv){
    assert(argc==1||argc==2);
    low120::init();
    for(int j:{2,0}){
        if(argc==1)low120::project(j);
        else{
            ofstream file(string(argv[1])+to_string(j)+".txt");assert(file);
            low120::project(j,&file);file.flush();assert(file);
        }
    }
}
#endif
