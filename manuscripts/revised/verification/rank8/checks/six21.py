"""The conductor pair (21,7)."""
from fractions import Fraction as F
from sixmode import columns
from sixpositive import up, tests, equal


def quadratic():
    for a,b in [(1,1),(F(-1,2),1),(0,-1),(0,0)]:
        for c,t in [(1,0),(0,F(3,2))]:
            for u in (-1,1):
                p,y,z = u*a*c,-u*b*c,u*a*t
                assert (314*p+29*y+186)**2<=10000*(20+26*p+7*y+11*z)
    x,y,h,L = tests(21,7)[1]
    assert 3-L-up(4*h/3)>F(32,1000)>F(4,40000)+2*up(F(8,40000))
    out = []
    for r,k,a,c,m,n,w,e,T,z in columns(21,7,F(67,1000),40000):
        assert 2-w-T>=F(152,100)
        R = min(w+T/2,5*w-2*T)
        gain = 3*21**2*(F(314,100)*e+F(29,100)*z)**2/up(21)
        lower = (F(13262,1000)-26*w-7*T-11*R+gain)/66
        out.append((r,k,a,c,int(10000*lower)))
    assert len(out)==9 and out[0]==(3,9,5,-1,1265)
    assert all(t[-1]>=1440 for t in out[1:])
    print("Conductors 21 and 7, irrational",out)
    print("Conductors 21 and 7, common",sorted({h for h,a in equal(21,7,F(67,1000))}))


def run():
    quadratic()


if __name__=="__main__":
    run()
