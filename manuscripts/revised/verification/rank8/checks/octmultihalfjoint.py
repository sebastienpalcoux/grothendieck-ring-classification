"""Check the two half masses at conductor 120, valuation 13/2."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import octmultihalfentry
from fractions import Fraction as Q
from octmultifivepairbound import lists,MODE,COND,ROOT,lower_root,upper_energy,sign


def bounds():
    def minimum(g, d):
        return g*(lower_root(d)+(Q(1,ROOT) if g<0 else 0))/d

    def test(b,c,data,u=0,d=0):
        v = [Q(x,32) for x in (32,32-b,b,16-c,c,16,16,32,0,32,0,32,0,-16,32,8,-16)]
        a=v[3]
        v[3]=1-v[4]
        entries=list(lists(v))
        assert entries[2][0]==1
        entries[2]=(1,a,entries[2][2])
        x,y,h,w,*r=[Q(g,10000) for g in data]
        if r:
            r,A,K=r[:7],r[7],r[8]
        assert w>=0
        top=x+y+h+w*sum(2*t-t*t for t in r)
        if r:
            top-=A*A+Q(1,3)
        count=0
        for i,mass,items in entries:
            px=x-w*sum(sign(MODE[i],g)*t*t for g,t in enumerate(r,1))
            py=y+2*w*sum(sign(MODE[i],g)*t for g,t in enumerate(r,1))
            vals=[]
            for l,(p,q,z) in enumerate(items):
                value=minimum(px*p+py*q+h*z,COND[i])
                if i==2 and r:
                    j=(1,-Q(1,3),0)[l//2]
                    e=(1,-1,0,0)[count]
                    value+=2*(A-Q(1,3)+K*(u*(1 if count>=2 else -1)+d*(Q(1,4)-e)))*j
                vals.append(value)
            if i==2:
                count+=1
            top+=mass*min(vals)
        assert count==4
        return top
    lo,hi=Q('.1185'),Q(1,7)
    for b,c in ((8,8),(12,0)):
        assert test(b,c,(15000,7500,10000,0))>8*lo+Q(1,10**5)
    for b,u,d,cap,data in (
        (8,1,0,21248,(61968, 74491, 38801, 4213, 3914, 6518, 11247, 10128, 7471, 16021, 15186, 5874, 10169)),
        (8,1,1,27456,(63120, 62380, 39522, 4292, 3914, 6518, 11247, 10128, 7471, 16021, 15186, 5874, 5730)),
        (8,1,2,51712,(99519, 60045, 43061, 4676, 3838, 6518, 11493, 10128, 7373, 16021, 15450, 5167, 4342)),
        (8,0,1,9344,(209956, 48356, 39934, 4336, 3838, 6518, 11493, 10128, 7373, 16021, 15450, 5167, 16374)),
        (12,1,0,21248,(70870, 76831, 42005, 4561, 4061, 6328, 11322, 8319, 8744, 13741, 17228, 5571, 10570)),
        (12,1,1,27456,(68531, 63007, 40618, 4411, 4061, 6328, 11322, 8319, 8744, 13741, 17228, 5571, 5883)),
        (12,1,2,51712,(97656, 59148, 43022, 4672, 4007, 6328, 11493, 8319, 8662, 13741, 17446, 5062, 4287)),
        (12,0,1,9344,(195560, 44993, 37115, 4030, 4007, 6328, 11493, 8319, 8662, 13741, 17446, 5062, 15267)),
    ):
        c=8 if b==8 else 0
        h,w,K=(Q(data[i],10000) for i in (2,3,-1))
        z=test(b,c,data,u,d)-8*max(h*p+w*upper_energy(p) for p in (lo,hi))
        z-=K*K*(u*u+Q(1,2)*u*d+Q(7,16)*d*d-Q(cap,32768))
        assert z>Q(1,10**5)


def quadratic(a,b,c,d,t,m,pos):
    # a A^2 + b D^2 + c A + d D, possible signature condition
    c=abs(c) if not pos else -c
    d=abs(d)
    if m==2:
        # |D| <= |A|, and if necessary A >= 0
        vals=[Q(0),-max(c,0)**2/(4*a),-max(c+d,0)**2/(4*(a+b))]
        if b*c>=a*d:vals.append(-c*c/(4*a)-d*d/(4*b))
        return min(vals)
    assert m==7 or m==0
    if m==0:t=Q(0)
    vals=[-c*c/(4*(a+t)),-d*d/(4*(b+t))]
    e=a*b+t*(a+b)
    if (b+t)*c>=t*d and (a+t)*d>=t*c:
        vals.append(-((b+t)*c*c-2*t*c*d+(a+t)*d*d)/(4*e))
    return min(vals)

def rays():
    v=[Q(x,32) for x in (32,20,12,32,0,16,16,32,0,32,0,32,0,-16,32,8,-16)]
    e=list(lists(v))
    assert e[2][0]==1
    e[2]=(1,Q(1,2),e[2][2])
    return e

@lru_cache(None)
def affine(data,lo,hi):
    x,y,h,w, *rest=data
    r=rest[:7]
    l2,l3,l5,l7,t2,t3,t5,t7,a,b,c,d,f=rest[7:]
    assert w>=0 and min(l2,l3,l5,l7)>0
    top=x+y+h+w*sum(2*v-v*v for v in r)
    top-=l2*t2*t2+l3*t3*t3+l5*t5*t5+l7*t7*t7
    j=0
    for i,mass,pairs in rays():
        px=x-w*sum(sign(MODE[i],g)*v*v for g,v in enumerate(r,1))
        py=y+2*w*sum(sign(MODE[i],g)*v for g,v in enumerate(r,1))
        D=COND[i]
        scores=[]
        for k,(u,v,z) in enumerate(pairs):
            m=px*u+py*v+h*z
            e=Q(0)
            if i==2:
                s=(1,-1,0,0)[j]
                g=(1,-Q(1,3),0)[k//2]
                m+=(2*l2*t2-a-b*(s-Q(1,4)))*u
                e+=l3*(2*t3*g-g*g)-l2*u*u/D
                e+=(c*(1 if j>=2 else -1)+d*(Q(1,4)-s))*g
            if i==1:
                m+=(2*l5*t5-f)*u
                e-=l5*u*u/D
            if i==5:
                m+=2*l7*t7*u
                e-=l7*u*u/D
            scores.append(m*(lower_root(D)+(Q(1,ROOT)if m<0 else 0))/D+e)
        if i==2:j+=1
        top+=mass*min(scores)
    assert j==4
    return top-8*max(h*v+w*upper_energy(v) for v in (lo,hi))

def angular(shape,sg,data,lo=Q('.1185'),hi=Q(1,7)):
    top=affine(data,lo,hi)
    l2,l3,l5,l7,t2,t3,t5,t7,a,b,c,d,f=data[11:]
    positive=0
    for s,u,x,v,k,t in shape:
        pos=bool(sg and s==4 and u==v==Q(1,2) and x==sg*Q(1,4) and k==2)
        positive+=pos
        left=quadratic(l2,l5,a*u+b*x,f*v,l7,k,pos)
        if t:
            left-=(c*u+d*x)**2/(4*l3)
        top+=s*left/8
    assert positive==int(bool(sg))
    return top

def shape(r):
    out=[(Q(s),Q(u,2),Q(x,32),Q(v,2),k,t)
         for s,u,x,v,k,t in zip(*[iter(r)]*6,strict=True)]
    rem=Q(7,2)-sum(s*x*x for s,u,x,v,k,t in out)
    assert rem>=0
    if rem:
        out.append((rem,Q(0),Q(1),Q(0),0,1))
    return out

SOURCE=Path(__file__).resolve().with_suffix(".cc")
HEADER=[
    "unit classes 32768 with odd projections 32768 reduction at eight 512",
    "q 16 unit subgroup 32768",
    "Even 488 440 144 9426",
    "Counts 2908 4 448 36",
    "Left 2140 77 36 18",
]


def certificates():
    bounds()
    proved=set()
    for line in SOURCE.with_suffix(".txt").read_text().splitlines():
        sg,n,*a=map(int,line.split())
        assert sg in (-1,0,1) and n>0
        key=tuple(a[:6*n])
        rows=shape(key)
        count,*a=a[6*n:]
        assert count in (1,3) and len(a)==24*count
        grid=[Q('.1185'),Q('.1215'),Q('.1245'),Q(1,7)][::3//count]
        for j in range(count):
            row=tuple(Q(z,10**9) for z in a[24*j:24*j+24])
            assert angular(rows,sg,row,grid[j],grid[j+1])>Q(1,10**6)
        assert (sg,key) not in proved
        proved.add((sg,key))
    assert len(proved)==42
    return proved


def check(output):
    lines=output.splitlines()
    assert lines[:5]==HEADER and len(lines)==41, lines[:5]
    expected=set()
    for line in lines[5:]:
        tag,flag,*key=line.split()
        assert tag=="Shape" and flag in ("0","1")
        for sg in ((1,-1) if int(flag) else (0,)):
            expected.add((sg,tuple(map(int,key))))
    assert expected==certificates()


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    folder=TemporaryDirectory()
    exe=Path(folder.name)/SOURCE.stem
    dst=Path(folder.name)/"signed.txt"
    src=octmultihalfentry.records()
    execute([os.environ.get("CXX","c++"),"-O3","-std=c++17",
             str(SOURCE),"-o",str(exe)],check=True)
    p=execute([str(exe),str(src),str(dst)],cwd=SOURCE.parent,
              stdout=PIPE,text=True,check=True)
    check(p.stdout)
    assert len(dst.read_text().splitlines())==2140
    return folder,dst


def records():
    return _data()[1]


def run():
    records()
    print("Conductor 120. All 488 remaining lifts with half masses at eight and sixty are excluded.")


if __name__=="__main__":
    run()
