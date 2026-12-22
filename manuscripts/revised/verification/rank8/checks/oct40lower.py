"""Conductor 40.  C++17, then rational dual inequalities.  No LP solver."""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
from pathlib import Path
import os, subprocess, tempfile

if not __debug__:
    raise RuntimeError("Enable assertions.")
HERE=Path(__file__).resolve().parent
ZERO=[F(0)]*7
E=F(1,10**9)
def lower_root(a):
    a=F(a)
    return F(isqrt(a.numerator * 10**40 // a.denominator),10**20)
def upper_root(a):
    return lower_root(a)+F(1,10**20)
def rad(a,d):
    n=F(a*a,d)
    return lower_root(n) if a>=0 else -upper_root(n)
def form(a):
    r,s,t,u,v,w,z=a
    return [(u-r+s-t-v+w-z,0),(r+s+t-u-v-w-z,0),
            (-r+s-t-u+v-w+z,0),(u-s-w,r-t+v-z),(w-s-u,r-t-v+z)]
def levels(key):
    t,a,b,c,d,e,f,g,h,r,v,_=[F(x,1024)for x in key[:12]]
    x=F(key[12],32);y=F(key[13],64)
    return [((t+2*r)/3,2*(t-r)/3,t-v),
            ((a+x)/2,(a-x)/2,(b+y)/2,(b-y)/2),
            (c,d),(e,f),(g,h)]
def bound(key,fix,x,y,h,t,A=ZERO,B=ZERO,L=(0,0,0,0)):
    # Sum A*p + B*y + t*z0. Position inverses in increasing numerical order.
    assert h>=0 and max(map(abs,[x,y,h,t,*A,*B,*L]))<10**6
    c=h+t
    val=x+y+t-F(h,7)+sum(A)+sum(B)
    lev=levels(key)
    assert all(min(w)>=0 and sum(w)<=1 for w in lev)
    if fix:assert all(sum(w)==1 for w in lev)
    else:assert not any(L)
    thirds=[(F(1),F(1)),(F(-1,3),F(1)),(F(0),F(-1,2))]
    for i,((a,u),(b,v),M) in enumerate(zip(form(A),form(B),lev)):
        a+=x;b+=y
        rows=[]
        for n,(j,k) in enumerate(thirds):
            if fix and i==1 and n:continue
            extra=0
            if i!=1 and n<2:
                extra=L[2*(i>=3)+n]*(1 if i in (0,3) else -1)
            if i==0:
                row=[rad(-abs(j*(a*m-b)-k*c*m),5) for m in (1,F(-1,2),0)]
            elif i==1:
                R=[j*a-k*c,-j*a+k*c,2*j*b,-2*j*b]
                row=[rad(min(r,-r/5),8) for r in R]
            else:
                d=20 if i==3 else 40
                f=1 if i==2 else 2
                ar=j*a+(k*c if i==2 else 0)
                ai=j*u+k*c*(1 if i==3 else -1 if i==4 else 0)
                row=[-f*upper_root((ar*ar+ai*ai)/d),
                     -2*f*abs(j)*upper_root((b*b+v*v)/d)]
            rows.append([r+extra for r in row])
        val+=sum(m*min(r) for m,r in zip(M,zip(*rows)))
    assert isinstance(val,F)
    return val/8-E

def proofs():
    text=iter((HERE/"oct40lower.txt").read_text().splitlines())
    def get():return list(map(F,next(text).split()))
    result={}
    for line in text:
        vals=list(map(int,line.split()))
        key,fix=tuple(vals[:-1]),vals[-1]
        assert len(key)==14 and key not in result
        l,x,y,*L=get()
        result[key]=(fix,None)
        assert l<bound(key,fix,x,y,F(0),F(1),L=L)
        if l>F(1,7)+E:continue
        assert 0<l<F(1,7)
        lo=[];hi=[]
        for i in range(7):
            for s in (1,-1):
                x,y,h,u,delta=get()
                A=ZERO.copy();B=ZERO.copy()
                A[i]=u;B[i]=s
                assert delta>=0 and bound(key,fix,x,y,h,F(0),A,B)+delta/196>0
                (lo if s==1 else hi).append(-s*(u+delta))
        x,y,h=get()
        A=[a*b for a,b in zip(lo,hi)]
        B=[-a-b for a,b in zip(lo,hi)]
        top=-bound(key,fix,x,y,h,F(0),A,B)
        assert top<8-(upper_root(6*(1-l))-lower_root(l))**2-E
        line=next(text)
        if line.startswith('keep '):
            result[key]=(fix,int(line.split()[-1]))
            continue
        x,y,h,t,*L=map(F,line.split())
        L,r=L[:4],L[4:]
        assert len(r)==7
        v=bound(key,fix,x,y,h,t,[-a*a for a in r],[2*a for a in r],L)
        assert v>max(7-30*l-12*lower_root(l*(1-6*l))+t*l,1+t/7)+E
    return result

def ratio():
    # The real mode ratio in line 8. No marking at three.
    key=(1024,512,512,512,512,1024,0,512,512,-256,1024,1024,-16,0)
    assert proofs()[key][1]==8
    assert bound(key,False,F('2.5'),F('.25'),0,1)>F('.1122')
    for r,x,y,a,u,target in [
        (0,34,'4.9','3.2','1.10 .54 .90 2.17 1.22 .63 .98','2.863'),
        (1,30,'4.5',5,'1.2 .5 1 2 1.1 .6 .9','2.712')]:
        v=list(map(F,u.split()))
        A=[-s*s-F(a)*(-1)**(i//4+r*i) for i,s in enumerate(v,1)]
        B=[2*s for s in v]
        assert bound(key,False,F(x),F(y),0,F('11.02'),A,B)>F(target)+E

def replay(lines,verbose=False):
    cases=proofs()
    ratio()
    seen=set();kept=Counter();orders=Counter()
    for line in lines:
        if not line.startswith('!'):
            print(line.strip())
            continue
        a=list(map(int,line.split()[1:]))
        key=tuple(a[13:25]+[x*32//(1<<a[0]) for x in (a[4],a[9])])
        fix,i=cases[key]
        assert not fix or a[-1]
        seen.add(key)
        if i is not None:
            # Last dyadic level. A single mode reaches the maximal order.
            if i in (0,1,3,4,5,7):
                assert a[0]==4
                t,A,B,C,D,E,F0,G,H,r,v,_=key[:12]
                if i==7:
                    assert 2*t-v==A+B==E+F0==G+H==1024 and C+D==768
                elif i in (0,5):
                    assert 2*t-v==A+B==C==E==G+H==1024 and B==H==512 and D==F0==0
                else:
                    assert 2*t-v==A+B==C==E+F0==G==1024 and B==512 and D==H==0
                continue
            kept[i]+=1
            assert a[:2]==[4,2]
            # c[40c] and b[40r,20,40c] vanish on every retained row.
            assert a[7]==0 and a[10:13]==[0,0,0]
            assert i==12 or a[5]==0  # c[40r] vanishes on the other lines.
            u=a[2]
            orders[i,u]+=1
            if i in (8,12) and u in (105,229):
                assert a[3:5]==[-4,-8] and a[7]==0
                assert a[5] in (-16,0,16) and (i==12 or a[5]==0)
                assert abs(a[6]) in ((8,) if u==105 else ((0,16) if i==8 else (0,)))
            if u not in (105,229):
                _,x,y,z,c=a[3:8]
                assert a[3]==-4 and abs(x)==abs(z)==8 and c==0
                assert y==0 or (abs(y)==16 and x==-8)
            if verbose:print(i,*a)
    assert seen==set(cases)
    assert orders==Counter({(i,u):n
        for i,col in zip((2,8,10,12),((0,0,0,0,3,0,0),(2,2,2,2,3,2,2),
                                      (2,2,2,2,3,2,2),(0,6,0,6,3,0,0)))
        for u,n in zip((60,105,144,228,229,243,255),col) if n})
    print("Remaining cases",sorted(kept.items()),sum(kept.values()))
def run():
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'o40'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                        str(HERE/'oct40lower.cc'),'-o',str(exe)],check=True)
        replay(subprocess.check_output([str(exe)],text=True).splitlines())

if __name__ == '__main__':
    run()
