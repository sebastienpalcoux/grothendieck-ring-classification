"""The unequal masses at eight and sixty in the multiquadratic field."""
from fractions import Fraction as Q
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os

import octmultihalfentry
from octmultifivepairbound import COND, MODE, ROOT, sign, lists, lower_root, upper_energy


def endpoints():
    # At sixty only the first two levels contribute.
    profile = [Q(x,32) for x in
        (32,28,4,24,8,8,24,32,0,32,0,32,0,-16,32,8,-16)]
    for k,(i,mass,pts) in enumerate(lists(profile)):
        if k==2:
            assert i==1 and mass==Q(3,4)
            mass=Q(1,2)
        if not mass:
            continue
        if i==2:
            first,second,third=pts[0]
            beta=int(k>=6)
            assert ((first,second,third), mass, beta) in (
                ((1,0,-1), Q(1,4),0),
                ((0,2,0),Q(1,8),1), ((0,-2,0),Q(5,8),1))
            pts=[(first*j*h, second*j*h, third*j3*h, (beta-Q(3,4))*j)
                 for j,j3 in ((1,1),(Q(-1,3),1),(0,Q(-1,2)))
                 for h in (1,Q(-1,5))]
        else:
            pts=[(*t,0) for t in pts]
        yield i,mass,pts


def rad(d,a):
    """Lower bound for a divided by sqrt(d)."""
    return a*(lower_root(d)+(Q(1,ROOT) if a<0 else 0))/d


def bound(x,y,t,r=(),c=0,bias=None):
    val=x+y+t+sum(2*u-u*u for u in r)
    for i,mass,pts in endpoints():
        a=x-sum(u*u*sign(MODE[i],g) for g,u in enumerate(r,1))
        if bias:
            a+=bias.get(MODE[i],0)
        b=y+sum(2*u*sign(MODE[i],g) for g,u in enumerate(r,1))
        val+=mass*min(rad(COND[i],a*p+b*q+t*z)+c*f for p,q,z,f in pts)
    return val


def small(m,n,d,e):
    # Minimum on b >= |a| of m*a^2 + n*b^2 + d*a/2 + e*b/2.
    vals=[Q(0)]
    if -e*m>=abs(d)*n:
        vals.append(-d*d/(16*m)-e*e/(16*n))
    for s in (1,-1):
        if s*d+e<0:
            vals.append(-(s*d+e)**2/(16*(m+n)))
    return min(vals)


def large(m,n,h,d,e):
    # Minimize also h*(a+b)^2, relaxing the absolute value in the penalty.
    return -((n+h)*d*d-2*h*d*e+(m+h)*e*e)/(4*(m*n+h*(m+n)))


def plane(row):
    x,y,t,*v=[Q(a,10000) for a in row]
    r=v[:7]
    d,e,m,n,h,l,j,k=v[7:]
    assert min(m,n,h)>0
    # Replace sqrt(8) by its lower bound since P_2 is negative.
    bias={2:2*m*l-Q(3,2)*d-m*lower_root(8)/12, 5:2*n*j-e/2, 7:2*h*k}
    res=bound(x,y,t,r,bias=bias)
    res-=m*(l*l+Q(1,96))+n*(j*j+Q(1,120))+h*(k*k+Q(1,120))
    res+=(small(m,n,d,e)+small(m,n,d,-e)+large(m,n,h,d,e))/2
    return res,t


def angles():
    x,y,c=(Q(v,10**4) for v in (24545,2727,5400))
    a=bound(x,y,1,c=c)/8
    x,y,c,*r=(Q(v,10**4) for v in (23454,74490,4183,2232,9060,11493,9798,6309,18078,15897))
    b=bound(x,y,0,r,c=c)/8
    assert bound(1,0,0,bias={2:-1})>Q(5,1000)
    assert a>Q(126,1000) and b>Q(124,100)
    assert max(map(upper_energy,(Q(126,1000),Q(1,7))))<Q(113,100)
    data=[
        (446612,74341,178947,2279,9256,11345,9584,6055,18169,16319,
         204096,168343,719689,480248,1103766,-268,-645,-786),
        (177485,72547,87659,2304,9143,11115,9803,6137,17941,16319,
         86326,56360,388451,164485,296864,-284,-645,-721)]
    cuts=(Q(11,100),Q(12,100),Q(1,7))
    for row,lo,hi in zip(data,cuts,cuts[1:]):
        val,t=plane(row)
        assert val-max(8*(upper_energy(z)+t*z) for z in (lo,hi))>Q(1,25)


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    angles()
    src=Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe=Path(folder)/src.stem
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(src),"-o",str(exe)],check=True)
        p=execute([str(exe),str(octmultihalfentry.records())],
                  cwd=src.parent,stdout=PIPE,text=True,check=True)
        assert p.stdout.splitlines()==[
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'Lifts 2908 240 40 1',
            'Multisets 720 240'],p.stdout
    print("Conductor 120. All forty lifts with masses 3/4 and 1/4 at eight and sixty are excluded.")


if __name__=="__main__":
    run()
