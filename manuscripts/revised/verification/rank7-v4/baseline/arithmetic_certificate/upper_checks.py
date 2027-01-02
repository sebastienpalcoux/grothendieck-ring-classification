"""Optional exact checks for the displayed estimates in degrees seven and five.

Run with Python 3.10+ and ordinary assertions. All arithmetic is rational.
"""
from fractions import Fraction as F
from itertools import accumulate, product
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Enable assertions")

def upper_root(x):
    x=F(x)
    m=10**12
    return F(1+isqrt(x.numerator*m*m//x.denominator),m)

def increments(bounds):
    return [a-b for a,b in zip(bounds,[0]+bounds[:-1])]

def check_seven():
    sums=[F(a,1000) for a in (1,80,200,340,500,690,1000)]
    assert all(F(6*j*(7-j),29)<(j-7*sums[j-1])**2
               and 7*sums[j-1]<j for j in range(2,7))
    a=increments(sums)
    assert a==sorted(a) and prod(a)*29**6>1
    assert (1-F(7,1000))**2>F(36,43)
    assert F(8,100)*1000>2+upper_root(6000)

def floors(c,s):
    b=2*upper_root(F(5,c))
    a=4*upper_root(F(1,c))
    return [(j*s-x)/5 for j,x in enumerate((a,b,b,a,F(0)),1)]

def check_five_odd():
    for c,s in ((71,F(1,2)),(61,F(11,20))):
        v=[F(a,1000) for a in (5,90,190,300,500)]
        assert all(x<=y for x,y in zip(v,floors(c,s)))
        assert prod(increments(v))*61**4>1
    cases=(
        (25,F(3,5),1700,(61,181,319,600),6100000),
        (11,F(31,45),175000,(5,143,309,688),4100000000),
        (11,F(39,55),31200,(13,155,326,709),260000000),
        (11,F(5,7),23700,(16,158,330,714),159000000),
        (11,F(7,9),3600,(41,196,381,777),8000000))
    for c,s,H,v,N in cases:
        b=floors(c,s)
        assert b[1]*H>2+upper_root(6*H)
        u=[F(1,H)]+[F(a,1000) for a in v]
        assert all(x<=y for x,y in zip(u[1:],b[1:]))
        a=increments(u)
        assert a==sorted(a) and prod(a)*N>1
    assert 225**5>cases[1][-1]
    assert 25**5*11**4>cases[2][-1]
    assert 49**5>cases[3][-1]
    assert 9**5*11**4>cases[4][-1]
    assert [pow(2,i,c) for c,i in zip((11,25,31,41,61),(2,4,6,8,12))]==[4,16,2,10,9]

def check_five_descent():
    for m,c in ((2,2),(4,1)):
        for j in range(1,5):
            assert m**5>(F(25,c*j)-1)**j
    assert F(55,63)**11>F(2,9) and F(10,9)**11>F(28,9)
    for c,t in ((25,F(5,8)),(11,F(29,40))):
        vals=floors(c,t)
        lower=list(map(F,('.01','.055','.08','.124')))
        assert all(x<y/j for j,(x,y) in enumerate(zip(lower,vals[1:]),2))
        assert prod(lower)*8**5*11**4>2000
        assert all((vals[j]-F(1,2000))/(j*t)>F(x)
                   for j,x in enumerate(('.027','.113','.155'),1))
        assert 1-vals[3]/t<F('.533')
        assert 1-vals[2]/t<F('.773')
        assert 1+F(533,27)+F(240,113)+F(227,155)<25
    assert 1-4*F(3,8)+2*F(3,8)**2/(1-F(25,32))==F(11,14)
    m=(43,156,185,398)
    assert all(F(a,1000)<=b-F(1,2000) for a,b in zip(accumulate(m),floors(11,F(69,88))[1:]))
    assert F(prod(m),1000**4)>F('.00049')
    assert F(43,1000)>F(1,24)

def sign(a,b):
    # Nonnegativity in Q(sqrt(5)).
    if a*b>=0: return a>=0 and b>=0
    return (a*a-5*b*b)*a>0

def check_third_operator():
    dyadic=((1,1),(-F(1,2),1),(0,-1),(0,0))
    ternary=((1,1),(-F(1,3),1),(0,1))
    total=F()
    for s,m,n in ((1,F(116,25),-F(27,80)),(-1,F(3103,800),F(111,160))):
        hits=0
        for (a,b),(c,d) in product(dyadic,ternary):
            u,v,w=F(23,10)*a*c,F(5,4)*b*c,F(a*d)
            # Re xi =(-1+s sqrt(5))/4. Re xi^2=Re xi^3=(-1-s sqrt(5))/4.
            r=u*u+v*v+w*w-(u*v+u*w+v*w)/2
            t=s*(u*v-u*w-v*w)/2
            assert sign(m-r,n-t)
            hits+=(m==r and n==t)
        assert hits>0
        t=upper_root(5)
        total+=2*upper_root((m+n*(t if n>0 else t-F(1,10**12)))/11)
    assert total<F('2.595')

def check_gap():
    # Non-ternary bounds at f=8,g even and f>=16, then the f=8,g odd exception.
    assert 1-F(1,8)-F(1,20)==F('.825')
    assert 1-F(1,16)-F(1,11)>F('.846')
    assert 1-F(1,8)-F(1,11)>F('.784')
    assert 1-F(1,4)-F(1,11)>F('.659')
    assert F(1,16)+F(1,27)<F(1,72)+F(1,11)<F('.105')
    v=F(1,8)+F(1,27)
    assert 1-v>F('.8379') and 2-2*v-10*F(1,27)>0
    assert 2*v-v*v-5*(F(1,64)+F(1,27**2))<F('.213')
    cases=(('.784','.65','.784','.149'),('.846','.65','.846','.19'),
           ('.8379','.6758','.574','.149'),('.895','.79','.58','.19'))
    for row in cases:
        s,q,z,w=map(F,row)
        assert (F('2.3')*s+F('1.25')*q+z-F('2.595'))/5-F('.0005')>w
    D=90000*24**2
    assert F('2.3')/D+F('1.25')*upper_root(F(7,D))<F('.0005')
    c=F('1.53')
    assert 1+upper_root(F(3,11))<c
    for x in ('.141','.167'):
        rho=F(x)
        assert upper_root(rho/D)+c*upper_root(upper_root(1/(rho*90000)))<F('.145')
        assert c*upper_root(1/(rho*90000*24))<F('.003')
    rho=F('.141')
    assert F(50,7)*rho-F(9,7)*upper_root(rho/D)>1

def check_norm_bounds():
    b=F('.00049')
    assert b*11**4*24**3>90000
    assert b*616**3>90000
    assert b*3**5*264**3>90000
    assert 11*b*352**3>90000 and 49*b*176**3>90000
    assert F(90000*24**2)/(b*88**5)<21

if __name__=="__main__":
    check_seven()
    check_five_odd()
    check_five_descent()
    check_third_operator()
    check_gap()
    check_norm_bounds()
    print("Septic and quintic estimates verified.")
