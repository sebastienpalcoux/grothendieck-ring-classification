"""Reproduce the short Pell, discriminant and exact projection checks."""
from fractions import Fraction
from math import gcd, isqrt

def square(n):
    return n >= 0 and isqrt(n)**2 == n

pell = [0, 1]
for i in range(2, 29):
    pell.append(2*pell[-1] + pell[-2])
for j, prime in ((1,3),(3,11),(5,19),(7,113)):
    assert pell[4*j] % prime == 0
    assert all(x % prime for x in pell[1:4*j])

def conductor_cost(f, min_w=1):
    s = Fraction(f-4, 4*f)
    return 4*s*s - s*s/(f+1) - Fraction(3, 4*f*min_w)
assert conductor_cost(21) > Fraction(1,21)
assert conductor_cost(55) > Fraction(1,5)
assert conductor_cost(15) > Fraction(1,13)
assert conductor_cost(45,5) > Fraction(1,5)
rows = []
for field, bound in ((5,53),(13,13)):
    for m in range(1, 8):
        for n in range(m, 8):
            f = 4 + m*m + n*n
            if f > bound or gcd(m,n) != 1 or m%2 == n%2:
                continue
            if square(f) or f%field == 0 and square(f//field):
                rows.append((field,m,n,f))
assert rows == [(5,1,2,9),(5,4,5,45),(13,1,2,9)]
assert Fraction(1,21)-Fraction(27,36*28)==Fraction(1,48)
assert [t for t in range(28,97,7) if t*(t-24)%21 == 0 and square(t*(t-24)//21)] == [42]
assert Fraction(25,1296)*Fraction(324,325)==Fraction(1,52)
print("Primitive Pell primes, three conductor rows, the unique ramified trace 42, and the sharp four-pair projection verified.")

for conductor, count, cap, primitive in ((12, 1, 12, [(1,1)]),(8, 3, 10, [])):
    field=conductor//4
    F=cap+1
    s=Fraction(F-1,4*F)
    assert (1+count)*s*s - s*s/(F+1) - Fraction(count,4*F) > Fraction(1,conductor)
    kept=[]
    for m in range(1,4):
        for n in range(m,4):
            F=m*m+n*n+1
            if F<=cap and gcd(m,n)==1 and (square(F) or F%field==0 and square(F//field)):
                kept.append((m,n))
    assert kept==primitive

# Check both orientations of the isolated conductor-24 coefficient equation.
assert [96-2*m*m*5-2*(m*m-n*n) for m,n in [(1,2),(2,1)]] == [92,50]

# Compare the Gaussian-root parametrization at conductor 8 against the
# primitive-pair and integral-coefficient equations through eight Pell levels.
B, P = 1, 0
examples=[]
for j in range(1, 9):
    B, P = 3*B+4*P, 2*B+3*P
    for A in range(3, min(201, isqrt((B+1)//2))+1, 2):
        if P%A:
            continue
        S=2*A*A-1
        z=P//A
        good=[]
        for m in range(1,isqrt(S)+1):
            n=isqrt(S-m*m)
            if not n or n*n!=S-m*m or gcd(m,n)!=1:
                continue
            numerator=2*m*n*(S+1)*z-m*m*(S+1)+n*n
            if numerator%(S*S)==0:
                good.append((m,n))
        assert len(good)==int(B%S==0)
        if good:
            m,n=good[0]
            assert (n*z-m)%S==0
            examples.append((j,A,m,n,z))
assert examples[0]==(2,3,4,1,4)
print("Conductor 24 coefficient reduction and eight Pell levels at conductor 8 verified.")

B,P=1,0
survivors=[]
for j in range(1,10):
    B,P=3*B+4*P,2*B+3*P
    for A in range(3,isqrt((B+1)//2)+1,2):
        S=2*A*A-1
        if P%A or B%S:
            continue
        z=P//A
        pairs=[]
        for m in range(1,isqrt(S)+1):
            n=isqrt(S-m*m)
            if m*m+n*n==S and (n*z-m)%S==0:
                pairs.append((m,n))
        assert len(pairs)==1
        m,n=pairs[0]
        H=(2*m*n*(S+1)*z-m*m*(S+1)+n*n)//(S*S)
        if 2*H*n!=2:
            survivors.append((j,A,m,n,z))
assert survivors==[(6,3,1,4,4620),(7,13,9,16,6214)]
assert 3*B+4*P-1 > 4620**2
assert 1572528==4+626**2+628**2+6*362**2
assert 907896==2*362*(626+628)
assert (3145049-1572528)**2<3*907896**2<(3145050-1572528)**2
print("Nine unrestricted conductor-eight divisor tests and the exact FP-dimension endpoint verified.")
