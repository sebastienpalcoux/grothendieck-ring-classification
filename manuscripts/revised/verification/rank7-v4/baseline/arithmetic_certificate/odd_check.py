"""Standalone check of the odd-dimensional reductions in small_integral.tex."""
from collections import Counter
from fractions import Fraction
from math import gcd
from itertools import combinations_with_replacement

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def spectra(n, f=(), u=Fraction(1)):
    if len(f)==n:
        yield f,1/u
        return
    lo = f[-1] if f else 7
    hi = int((2*(n-len(f))+1)/u)
    for d in range(lo,hi+1,2):
        if u*d>2:
            yield from spectra(n,f+(d,),u-Fraction(2,d))

got=[]
for n in 4,5:
    leaves=list(spectra(n))
    assert len(leaves)=={4:10,5:284}[n]
    for f,D in leaves:
        if D.denominator==1 and D>f[-1] and all(D%d==0 for d in f) and (D-1-2*n)%16==0:
            got.append((int(D),f))
assert sorted(got)==[
    (105,(7,7,7,15)),(171,(9,9,9,9,19)),(203,(7,7,7,29,29)),
    (315,(7,7,7,21,45)),(315,(7,9,9,9,45)),(315,(7,9,9,15,15)),
    (22155,(7,7,7,15,211))
]
for D,f in got:
    if D!=315:
        m=f[0]
        assert 2*f.count(m)==m-1 and D//m%m==1
        assert all(gcd(i,m)==1 for i in f if i!=m)
    elif f.count(7)==3:
        assert D%49!=7
assert not any(sum(x*x for x in ds)==157 for ds in combinations_with_replacement(range(5,13,2),5))
assert not any(i*i+j*j==138 for i in range(12) for j in range(12))
print(sorted(got))

# Noncommutative integral cases in ranks six and seven.
from math import isqrt


def matrix_cases(rank):
    F = Fraction
    assert rank in (6,7)
    count = tested = 0
    for b in range(3,19):
        s = 1-F(2,b)
        for f in range(2,int((rank-4)/s)+1):
            u = s-F(1,f)
            if u <= 0:
                continue
            for h in (range(f,int(2/u)+1) if rank == 7 else (None,)):
                v = u-F(1,h) if h else u
                if v <= 0 or 1%v:
                    continue
                D = int(1/v)
                if D < rank or D%b or D%f or (h and D%h):
                    continue
                count += 1
                d = D*f*(h or 1)
                if h != f and isqrt(d)**2 != d:
                    continue
                tested += 1
                yield D,b,f,h
    assert (count,tested) == {6:(4,1), 7:(45,17)}[rank]


def sums_of_squares(total, size, lo=1):
    if size == 0:
        if total == 0:
            yield ()
        return
    for i in range(lo,isqrt(total//size)+1):
        for values in sums_of_squares(total-i*i,size-1,i):
            yield (i,)+values


def verify_matrix_cases():
    assert list(matrix_cases(6)) == [(6,3,6,None)]
    numbers = {}
    survivors = []
    for D,b,f,h in matrix_cases(7):
        for tail in sums_of_squares(D-1,6):
            n = 1+tail.count(1)
            if D%n or (f==2 and n!=2):
                continue
            numbers.setdefault((D,b,f,h),set()).add(n)
            if b==3 and n%3==0:
                d = (1,)+tail
                for z in set(d)-{1}:
                    for x in set(d):
                        if tuple(sorted([1]*3+[z]+[x]*3))==d:
                            survivors.append((D,z,x))
    assert numbers == {(24,4,3,8):{3}, (24,3,4,24):{3}, (60,3,4,15):{2,3,4},
                       (45,3,5,9):{1,3,5}, (42,3,6,7):{1,2,6}}
    assert sorted(survivors)==[(24,3,2),(42,6,1),(60,3,4)]
    print('Integral matrix block: 4 -> 1 in rank six, 45 -> 17 -> 5 in rank seven.')


def odd_seven():
    # Three conjugate pairs, including codegrees 3 and 5.
    rows = []
    for f in (3,5,7):
        for tail,D in spectra(3,(f,),1-Fraction(2,f)):
            if D.denominator==1 and all(D%d==0 for d in tail) and D%16==7:
                rows.append((int(D),tail))
    assert sorted(rows)==[(7,(7,7,7)), (39,(3,13,13)), (55,(5,5,11)), (903,(3,7,43))]
    assert list(sums_of_squares(27,3))==[(1,1,5),(3,3,3)]
    assert list(sums_of_squares(18,2))==[(3,3)]
    assert list(sums_of_squares(450,2))==[(3,21),(15,15)]
    print('Integral odd dimension:', sorted(rows))


verify_matrix_cases()
odd_seven()


def odd_matrix_pair():
    spectra11 = []
    for b in range(5,16,2):
        for f in range(3,16,2):
            v = 1-Fraction(2,f)-Fraction(4,b)
            if v>0 and 1%v==0:
                D = int(1/v)
                if D>=11 and D%2 and D%f==0 and D%b==0:
                    spectra11.append((f,b,D))
                    assert D%16!=11
    assert sorted(spectra11)==[(3,13,39),(3,15,15),(5,7,35),(11,5,55),(15,5,15)]


odd_matrix_pair()
