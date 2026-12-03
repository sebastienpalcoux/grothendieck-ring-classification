"""Exact high-dimension sieve outside the common codegree four, conductor eight."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from verify_quadratic_lowmass import sphere, dot, det


def arithmetic():
    lines, isolated = set(), set()
    for a,b in ((3,12),(5,5),(4,4)):
        mass = 1-Q(1,a)-Q(1,b)
        for L in range(8,97,8):
            for h in range(2,35,2):
                if 8*h*h >= L*L or (96-L)**2 < 8*h*h:
                    continue
                N = (L*L-8*h*h)//4
                if N<=L or L*L%N:
                    continue
                s = mass-Q(L,N)
                remaining = Q(1,8)-Q(8*h*h,N*N)
                if s<=0 or remaining<=0:
                    continue
                if s*s<=remaining:
                    lines.add((a,b,L,h))
                    continue
                A,B=6,2
                while s*s*Q(A-2,A+2)<=remaining:
                    T,z,norm=(2+A)/s,B/s,(2+A)/(s*s)
                    if (T.denominator==z.denominator==1 and not T%8
                        and not (T-z)%2 and not (T*T)%norm
                        and (T>606 or 8*z*z>(606-T)**2)):
                        isolated.add((a,b,L,h,T,z))
                    A,B=3*A+8*B,A+3*B
    assert not isolated and lines == {(3,12,24,6),(4,4,24,6),(4,4,32,8),
                                        (4,4,40,10),(4,4,48,12)}


def check_frames():
    count, passed = 0, 0
    for r in [(1,-1,-1,0,0,0),(1,1,-1,0,0,0)]:
        for tt in sphere(11,5):
            t=(1,)+tt
            if dot(r,t):
                continue
            for cc in sphere(5,5):
                c=(1,)+cc
                if dot(r,c) or dot(t,c):
                    continue
                for bb in sphere(3,5):
                    b=(0,)+bb
                    if dot(r,b) or dot(t,b) or dot(c,b)!=3:
                        continue
                    count+=1
                    rows=[v[1:] for v in (r,t,c,b)]
                    v=[0]+[(-1)**j*det([row[:j]+row[j+1:] for row in rows])
                           for j in range(5)]
                    h=[4*((i==0)-Q(r[i],3)-Q(t[i],12)-Q(c[i]-b[i],3))
                       for i in range(6)]
                    if any(v) and all(v[i] or (h[i].denominator==1 and h[i]>=1)
                                      for i in range(6)):
                        passed+=1
    assert (count,passed)==(192,0)


def check_forty():
    # Two rational fours with signs, or real/imaginary axes of a Gaussian pair.
    signed=[(1,)+r for r in sphere(3,5) if min(r)<0]
    supports={tuple(sorted((a[i],b[i]) for i in range(1,6)))
              for a,b in product(signed,repeat=2) if not dot(a,b)}
    shapes=[((1,)+tuple(x for x,y in w),(1,)+tuple(y for x,y in w))
            for w in supports]
    shapes.append(((1,-1,0,0,0,0),(0,0,1,-1,0,0)))
    for a,b in shapes:
        for cc in sphere(9,5):
            c=(1,)+cc
            if dot(a,c) or dot(b,c):
                continue
            for dd in sphere(5,5):
                d=(0,)+dd
                assert dot(a,d) or dot(b,d) or dot(c,d)!=5


if __name__=='__main__':
    arithmetic()
    check_frames()
    check_forty()
    print('One putative line above 303; all 192 dimension frames excluded.')
