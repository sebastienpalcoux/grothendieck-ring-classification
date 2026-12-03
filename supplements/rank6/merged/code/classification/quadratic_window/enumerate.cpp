// Enumerate quadratic dimension vectors and solve for their symmetric triple tensors.
// Run as enumerate LOWER UPPER [discriminant doubled-rational-part doubled-radical-coefficient].
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Integer = long long;
using Product = array<int,6>;
int lower_limit, upper_limit, field, trace_dimension, radical_dimension;
array<int,6> a{}, b{}, floor_dim{}, dual{};
long long vector_count=0, local_count=0, tensor_count=0;
int selected_field=0, selected_trace=0, selected_radical=0;
vector<bool> allowed_radicals;
vector<Product> products[6][6];
int variable[6][6][6];
array<int,35> values;

int integer_sqrt(int n) {
    int x=0;
    while ((x+1)*(x+1)<=n) ++x;
    return x;
}
bool fundamental(int c) {
    int n=c;
    if (c%4!=1) {
        if (c%4 || (c/4%4!=2 && c/4%4!=3)) return false;
        n=c/4;
    }
    for(int p=2;p*p<=n;++p) if(n%(p*p)==0) return false;
    return true;
}
bool greater_than(int trace, int radical, int bound) {
    Integer gap=2LL*bound-trace;
    return gap<0 || Integer(field)*radical*radical>gap*gap;
}
void decompose(int i,int j,int k,int real,int radical,Product& out) {
    if(real<0 || radical<0) return;
    if(k==4) {
        const int left_cap=min({floor_dim[i],floor_dim[j],floor_dim[4]});
        const int right_cap=min({floor_dim[i],floor_dim[j],floor_dim[5]});
        const int det=a[4]*b[5]-a[5]*b[4];
        if(det) {
            const int num_left=real*b[5]-a[5]*radical;
            const int num_right=a[4]*radical-real*b[4];
            if(num_left%det || num_right%det) return;
            out[4]=num_left/det;
            out[5]=num_right/det;
            if(out[4]>=0 && out[4]<=left_cap && out[5]>=0 && out[5]<=right_cap)
                products[i][j].push_back(out);
            return;
        }
        if(real*b[5]!=radical*a[5]) return;
        const int v=a[5]?a[5]:b[5];
        const int w=a[5]?a[4]:b[4];
        const int target=a[5]?real:radical;
        for(int left=0;left<=left_cap;++left) {
            const int rhs=target-w*left;
            if(rhs<0 || rhs%v || rhs/v>right_cap) continue;
            out[4]=left;
            out[5]=rhs/v;
            products[i][j].push_back(out);
        }
        return;
    }
    int bound=min({floor_dim[i],floor_dim[j],floor_dim[k]});
    if(a[k]) bound=min(bound, real/a[k]);
    if(b[k]) bound=min(bound, radical/b[k]);
    for(int n=0;n<=bound;++n) {
        out[k]=n;
        decompose(i,j,k+1,real-n*a[k],radical-n*b[k],out);
    }
}
array<int,3> sorted_triple(int i,int j,int k) {
    array<int,3> result{i,j,k};
    sort(result.begin(),result.end());
    return result;
}
void test_associativity() {
    int fusion[6][6][6], height=0;
    for(int i=0;i<6;++i) for(int j=0;j<6;++j) for(int k=0;k<6;++k) {
        int n;
        if(i==0) n=(j==k);
        else if(j==0) n=(i==k);
        else if(k==0) n=(i==dual[j]);
        else n=values[variable[i][j][dual[k]]];
        fusion[i][j][k]=n;
        height=max(height,n);
    }
    if(height<10) return;
    for(int i=1;i<6;++i) for(int j=i+1;j<6;++j) for(int v=1;v<6;++v) for(int k=0;k<6;++k) {
        int difference=0;
        for(int h=0;h<6;++h)
            difference+=fusion[i][v][h]*fusion[j][h][k]-fusion[j][v][h]*fusion[i][h][k];
        if(difference) return;
    }
    ++tensor_count;
    cout<<field<<' '<<trace_dimension<<' '<<radical_dimension<<' '<<height;
    for(int i=0;i<6;++i) cout<<' '<<a[i]<<' '<<b[i];
    for(int i:dual) cout<<' '<<i;
    for(int i=1;i<6;++i) for(int j=i;j<6;++j) for(int k=j;k<6;++k)
        cout<<' '<<values[variable[i][j][k]];
    cout<<'\n';
}
struct ProductConstraint { int i,j; vector<Product> choices; };
void solve(const vector<ProductConstraint>& constraints) {
    if(constraints.empty()) { test_associativity(); return; }
    vector<ProductConstraint> remaining;
    unsigned smallest=0;
    for(const auto& eq:constraints) {
        ProductConstraint next{eq.i,eq.j,{}};
        for(const auto& choice:eq.choices) {
            bool consistent=true;
            for(int k=1;k<6;++k) {
                int known=values[variable[eq.i][eq.j][k]];
                if(known!=-1 && known!=choice[k]) consistent=false;
            }
            if(consistent) next.choices.push_back(choice);
        }
        if(next.choices.empty()) return;
        remaining.push_back(move(next));
        if(remaining.back().choices.size()<remaining[smallest].choices.size()) smallest=remaining.size()-1;
    }
    swap(remaining[smallest],remaining.back());
    ProductConstraint next=move(remaining.back());
    remaining.pop_back();
    for(const auto& choice:next.choices) {
        vector<int> fresh;
        bool consistent=true;
        for(int k=1;k<6;++k) {
            int id=variable[next.i][next.j][k];
            if(values[id]==-1) { values[id]=choice[k]; fresh.push_back(id); }
            else if(values[id]!=choice[k]) { consistent=false; break; }
        }
        if(consistent) solve(remaining);
        for(int id:fresh) values[id]=-1;
    }
}
void try_duality() {
    for(int i=0;i<6;++i) if(dual[dual[i]]!=i || a[i]!=a[dual[i]] || b[i]!=b[dual[i]]) return;
    vector<array<int,3>> variables;
    for(int i=1;i<6;++i) for(int j=1;j<6;++j) for(int k=1;k<6;++k) {
        auto name=min(sorted_triple(i,j,k),sorted_triple(dual[i],dual[j],dual[k]));
        auto pos=find(variables.begin(),variables.end(),name);
        variable[i][j][k]=pos-variables.begin();
        if(pos==variables.end()) variables.push_back(name);
    }
    vector<ProductConstraint> constraints;
    for(int i=1;i<6;++i) for(int j=i;j<6;++j) {
        if(sorted_triple(0,i,j)>sorted_triple(0,dual[i],dual[j])) continue;
        ProductConstraint eq{i,j,{}};
        for(const auto& choice:products[i][j]) if(choice[0]==(i==dual[j])) eq.choices.push_back(choice);
        if(eq.choices.empty()) return;
        constraints.push_back(move(eq));
    }
    values.fill(-1);
    solve(constraints);
}
void try_vector() {
    ++vector_count;
    for(int i=0;i<6;++i) floor_dim[i]=(a[i]+integer_sqrt(field*b[i]*b[i]))/2;
    if(*max_element(floor_dim.begin(),floor_dim.end())<10) return;
    bool large=false;
    for(int i=1;i<6;++i) for(int j=i;j<6;++j) {
        int real=a[i]*a[j]+field*b[i]*b[j], radical=a[i]*b[j]+a[j]*b[i];
        if(real%2 || radical%2) return;
        products[i][j].clear();
        int copies=0;
        for(int k=1;k<6;++k) if(a[k]==a[i] && b[k]==b[i]) ++copies;
        for(int unit=0;unit<=1;++unit) {
            if(unit && (a[i]!=a[j] || b[i]!=b[j])) continue;
            if(!unit && i==j && copies==1) continue;
            Product out{}; out[0]=unit;
            decompose(i,j,1,real/2-2*unit,radical/2,out);
        }
        if(products[i][j].empty()) return;
        for(const auto& choice:products[i][j]) if(*max_element(choice.begin(),choice.end())>=10) large=true;
    }
    if(!large) return;
    ++local_count;
    iota(dual.begin(),dual.end(),0);
    do { try_duality(); } while(next_permutation(dual.begin()+1,dual.end()));
}
void real_parts(int i,int remaining,int height) {
    int low=b[i]?0:2;
    if(i>1 && b[i]==b[i-1]) low=max(low,a[i-1]);
    for(int v=low;v*v<=remaining;++v) {
        if((v-field*b[i])%2) continue;
        a[i]=v;
        int h=height+v*b[i];
        if(i<5) real_parts(i+1,remaining-v*v,h);
        else if(v*v==remaining && allowed_radicals[h]) { radical_dimension=h; try_vector(); }
    }
}
// For a prescribed scalar product, discard every branch violating Cauchy--Schwarz.
void constrained_real_parts(int i, int remaining, int dot_remaining) {
    if (i==6) {
        if (remaining==0 && dot_remaining==0) try_vector();
        return;
    }
    if (dot_remaining<0) return;
    int b_norm=0;
    for(int j=i;j<6;++j) b_norm+=b[j]*b[j];
    if(Integer(dot_remaining)*dot_remaining>Integer(remaining)*b_norm) return;
    int low=b[i]?0:2;
    if(i>1 && b[i]==b[i-1]) low=max(low,a[i-1]);
    for (int v=low; v*v<=remaining; ++v) {
        if ((v-field*b[i])%2) continue;
        a[i]=v;
        constrained_real_parts(i+1,remaining-v*v,dot_remaining-v*b[i]);
    }
}
void radical_parts(int i,int squared) {
    if(i<6) {
        for(int v=i==1?0:b[i-1];field*(squared+(6-i)*v*v)<=2*upper_limit;++v) {
            b[i]=v; radical_parts(i+1,squared+v*v);
        }
        return;
    }
    if(!squared) return;
    trace_dimension=field*squared;
    if(selected_trace && trace_dimension!=selected_trace) return;
    allowed_radicals.assign(2*upper_limit+1,false);
    bool possible=false;
    for(int h=1;Integer(field)*h*h<Integer(trace_dimension)*trace_dimension;++h) {
        if(selected_radical && h!=selected_radical) continue;
        if(greater_than(trace_dimension,h,upper_limit) || !greater_than(trace_dimension,h,lower_limit)) continue;
        Integer n=Integer(trace_dimension)*trace_dimension-Integer(field)*h*h;
        if(n%4 || (4LL*trace_dimension*trace_dimension)%n) continue;
        if(16LL*field*field*h*h>n*n) continue;
        allowed_radicals[h]=true; possible=true;
    }
    if (!possible) return;
    if (lower_limit < 1650) real_parts(1,trace_dimension-4,0);
    else for (int h=1;h<int(allowed_radicals.size());++h) if(allowed_radicals[h]) {
        radical_dimension=h; constrained_real_parts(1,trace_dimension-4,h);
    }
}
int main(int argc,char** argv) {
    assert(argc==3 || argc==6);
    lower_limit=atoi(argv[1]); upper_limit=atoi(argv[2]);
    assert(0<=lower_limit && lower_limit<upper_limit && upper_limit<=5000);
    if(argc==6) { selected_field=atoi(argv[3]); selected_trace=atoi(argv[4]); selected_radical=atoi(argv[5]); }
    a[0]=2;
    for(field=5;field<=77;++field) if(fundamental(field) && (!selected_field || selected_field==field)) {
        if (lower_limit>=1650 && field!=5 && field!=8 && field!=12 && field!=13 &&
            field!=17 && field!=21 && field!=24 && field!=29) continue;
        radical_parts(1,0);
    }
    cerr<<vector_count<<' '<<local_count<<' '<<tensor_count<<'\n';
}
