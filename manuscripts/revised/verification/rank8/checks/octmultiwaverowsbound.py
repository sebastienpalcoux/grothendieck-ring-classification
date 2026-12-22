"""The angular inequality for signature five on the support at 24,120."""
from fractions import Fraction as Q
from octmultifivepairbound import lists, sign, lower_root, MODE, COND, ROOT, upper_energy
from octmultiwavebound import ROWS as INITIAL, CONTACT

# Same first five entries as in octmultiwavebound.py. Then the lower
# endpoint at scale 10000, and thirteen entries at scale one million.
ROWS = (
    (6, 6, 0, -8, 16, 1233, 274078, 35660, 90842, 11719, 1453987, 483440, 478422, 1241004, 1272618, 1124039, 1093176, 80687, 82190),
    (8, 0, 0, -8, 16, 1230, 281751, 60044, 107307, 13676, 1463399, 567178, 428268, 950889, 1529163, 958672, 1251175, 124417, 81371),
    (8, 0, 4, -8, 16, 1187, 239993, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 119997, 102062),
    (4, 12, 0, -6, 16, 1233, 334671, 73168, 125454, 16184, 1552154, 553787, 478450, 1435698, 1086280, 1318488, 884201, 32275, 93979),
    (8, 0, 0, -6, 16, 1235, 690493, 1082902, 386054, 50212, 1426700, 547764, 441879, 975168, 1505692, 951117, 1278576, 117354, 102062),
    (4, 12, 4, -6, 16, 1233, 197962, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 32275, 98981),
)
def minimum(pars, x, y, h, w, *data):
    a, b, X, R, V = [Q(k,16) for k in pars]
    profile = ((1+V)/2,1-a,a,1-b,b,1,0,1,0,Q(1,2),Q(1,2),Q(1,2),Q(1,2),0,V,X,R)
    r=data[:7]
    u,v=data[7:]
    val=x+y+h+w*sum(2*z-z*z for z in r)-u*u-v*v
    for i,mass,rays in lists(tuple(map(Q,profile))):
        if not mass:
            continue
        m,d=MODE[i],COND[i]
        A=x-w*sum(z*z*sign(m,g) for g,z in enumerate(r,1))
        B=y+2*w*sum(z*sign(m,g) for g,z in enumerate(r,1))
        A-=2*(u if m==5 else v if m==3 else 0)
        def local(p,q,t):
            f=A*p+B*q+h*t
            b=f*(lower_root(d)+(Q(1,ROOT) if f<0 else 0))/d
            return b-p*p/Q(d) if m==5 else b
        val+=mass*min(local(*ray) for ray in rays)
    return val


def verify():
    lo={r[:5]:r[7] for r in INITIAL if r[8]==0}
    wanted={p for p in CONTACT if p[:2]!=(4,8) and p[:2]!=(2,14)}
    assert {r[:5] for r in ROWS}==wanted
    for row in ROWS:
        p=row[:5]
        assert lo[p]==row[5]
        x,y,h,w,*a=(Q(i,1000000) for i in row[6:])
        assert w>=0
        m=minimum(p,x,y,h,w,*a)
        for z in (Q(row[5],10000),Q(1,7)):
            assert m-8*(h*z+w*upper_energy(z))>Q(1,10**6)


if __name__=="__main__":
    verify()
