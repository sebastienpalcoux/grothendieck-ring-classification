// The W-projection of the geometric supports at 3 and 5.
#define OCT60_JOINTSECOND_EXTRA
#include "oct60jointsecond.cc"

namespace project1791 {
using namespace gg;
namespace cc=contactcost1791;
namespace sn=sixnorm1791;
namespace db=doublebudget1791;
namespace ts=twosupport1791;
namespace yn=ynorm1791;
using cc::Counts;
using sn::Phases;
using C=sn::C;
using Rows=vector<const Orbit*>;
struct Lists {
    const Shell& sh;
    set<Counts> first;
    map<Counts,bool> sparse;
    Lists(const Regular&w,const Phases&p):sh(p[0]){
        vector<Rows> selected;
        fiveorbit1791::classes5(w,p,true,0,&selected);
        for(auto&v:selected){
            Counts c;
            for(auto o:v)c[o]+=o->rows.size();
            first.insert(c);
        }
        map<C,const Orbit*> owner;
        for(auto o:sh.rows)for(int g=0;g<8;g++)
            owner[sn::translate({db::row(o),{}},g).first]=o;
        sn::Search a(w,sh);
        a.inspect([&](const Vec<6>&ls){
            Counts c;bool even=false;
            for(int h:ls)if(h>=0)for(auto&[r,d]:a.options[h].rows){
                c[owner.at(r)]++;
                even|=!db::odd(r);
            }
            sparse[c]|=even;
        });
    }
    map<Counts,bool> all(){
        map<Counts,bool> out;
        for(auto&a:first)for(auto&[b,even]:sparse){
            auto c=cc::merge(a,b);
            if(!cc::fits(c,sh.cost))continue;
            D5 cap=sh.cost;
            for(auto [o,n]:c)for(int j=0;j<5;j++)
                cap[j]-=(n/int(o->rows.size()))*o->cost[j];
            auto visit=[&](auto&&self,int i,D5 r)->void{
                if(r==D5{}){out[c]|=even;return;}
                for(int k=i;k<int(sh.rows.size());k++){
                    auto o=sh.rows[k];if(!below(o->cost,r))continue;
                    c[o]+=o->rows.size();
                    self(self,k,minus5(r,o->cost));
                    if(!(c[o]-=o->rows.size()))c.erase(o);
                }
            };
            visit(visit,0,cap);
        }
        return out;
    }
};
pair<int,int> contacts(const Counts& c) {
    Vec<2> cap{};
    for(auto [o,n]:c){
        auto row=db::row(o);
        if(db::odd(row))continue;
        for(int j:{0,1}){
            bool four=j==0?yn::action(row,4):quantum1791::twenty(row);
            int m=four?4:8;
            if(n<m)continue;
            assert((m*o->cost[2+j])%(128*o->rows.size())==0);
            cap[j]+=m*(n/m)*o->cost[2+j]/int(o->rows.size());
        }
    }
    return {cap[0],cap[1]};
}
void test(const Z&z,const Basis&H,const Regular&w,Phases p){
    bool a=z[R+3];
    assert(z[T]==P&&z[T+1]==P&&z[V]==P&&z[V+1]==P&&z[R]==P/2&&!z[R+1]);
    for(int i=2;i<5;i++)assert(z[T+i]==3*P/4&&!z[V+i]);
    assert(abs(z[R+2])==(a?0:P/4)&&abs(z[R+3])==(a?P/4:0));
    cc::shorten(p,H);
    quantum1791::rotations(H,p);
    for(int k=0;k<4;k++){
        auto c=sn::translate({ts::row(w.a[0],0,0),{}},2*k).first;
        auto f=ts::rat(ts::rot(c))[2];
        assert((f.a&1)&&(f.b&7)==4);
    }
    Lists b(w,p);
    auto all=b.all();
    set<Counts> check;
    map<pair<int,int>,int> used;
    for(auto&[c,even]:all){
        auto [x,y]=contacts(c);
        if(a&&x>128){
            Counts tag;
            for(auto [o,n]:c)if(o->cost[0]||o->cost[1])tag[o]=n;
            check.insert(tag);continue;
        }
        assert(!even);
        assert(x<=128&&(!a||y<=128));
        assert(!x||y<=128);
        ++used[{x,y}];
    }
    for(auto&tag:check){
        auto q=p;auto&t=q[0].rows;
        t.erase(remove_if(t.begin(),t.end(),[&](auto o){
            return (o->cost[0]||o->cost[1])&&!tag.count(o);
        }),t.end());
        assert(fiveorbit1791::supported(w,q,true));
    }
    assert(used.size()==(a?3:5));
    assert(used[make_pair(0,0)]==(a?299:467));
    assert(used[make_pair(0,128)]==(a?80:173));
    assert(used[make_pair(128,128)]==(a?9:10));
    if(!a)assert(used[make_pair(0,256)]==74&&used[make_pair(0,384)]==9);
    assert(b.first.size()==(a?245:235)&&b.sparse.size()==(a?167:290));
    assert(all.size()==(a?406:733)&&check.size()==(a?8:0));
}
void run(fiveorbit1791::Next action){
    int total=0,left=0,right=0;set<int> orders;
    jointsecond1791::run([&](int j,const Basis&H,const Z&z,int mask,
              transfer::Evaluator&e,wjoint::Vacuum&v,Phases&p,bool miss,int signs){
        if(j==38&&z[T+2]==3*P/4){
            test(z,H,e.w,p);
            if(z[R+3])++left;else ++right;
            return;
        }
        ++total;orders.insert(j);action(j,H,z,mask,e,v,p,miss,signs);
    });
    assert(total==6&&orders.size()==3&&left==4&&right==2);
    cout<<"Projection costs "<<left<<" "<<right<<" "<<total<<" "<<orders.size()<<endl;
}
}
#ifndef OCT60_PROJECT_EXTRA
int main(){wide::init();energy1791::read();project1791::run([](auto&&...){});}
#endif
