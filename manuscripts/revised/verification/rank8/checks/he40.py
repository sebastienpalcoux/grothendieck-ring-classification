"""Exact verification of the two-orbit associator over Fib+ times Semion+.

Run with Python 3.9+ and a C++17 compiler. The certificate is independent
of how the numbers were found. See the manuscript for the bounds in the exact verification.
"""
from fractions import Fraction
from itertools import product
from math import factorial, gcd, isqrt, lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import os

HERE = Path(__file__).resolve().parent
A = (0, 1, 1, 2, 3, 3)  # the six summands of (1+2f)(1+g)
I = range(6)
LABELS = range(4)       # 1, f, g, fg
G = 2
NV = 733
ONE = 2 * NV + 53      # variable indices for V, conjugate V, metric, unit

def require(ok, message):
    if not ok:
        raise ValueError(message)

def fusion(a, b):
    return (a ^ b, (a ^ b) ^ 1) if a & b & 1 else (a ^ b,)

def braid(a, b, r):
    """Exponent of the inverse braiding in powers of zeta_120."""
    phase = -30 if a & b & 2 else 0
    if a & b & 1:
        phase += -36 if r & 1 else 48
    return phase

def recouple(a, b, c, r, p, q):
    """Coefficient ((ab)_p c)_r -> (a(bc)_q)_r as (zeta power, h^-1 power)."""
    phase = 60 if a & b & c & 2 else 0
    if a & b & c & r & 1:
        if (p ^ q) & 1:
            return phase, 1
        if q & 1:
            phase += 60
        return phase, 2
    return phase, 0

def basis(r):
    special = [(-1, -1)] if r == G else []
    return special + [(a, b) for a, b in product(I, repeat=2) if r in fusion(A[a], A[b])]

PAIRS = [basis(r) for r in LABELS]
OFF = [sum(len(B)**2 for B in PAIRS[:r]) for r in LABELS]
def index(r, i, j):
    return OFF[r] + i * len(PAIRS[r]) + j

# A matrix is a list of terms (row, column, scalar variable, zeta power, inverse h power).
def entry(i, j, v=ONE, z=0, k=0):
    return (i, j, v, z % 120, k)

def small_equations(r, U):
    P = PAIRS[r]
    n = len(P)
    base = 2 * NV + sum(map(len, PAIRS[:r]))
    V, Vadj, M, B, T, Id = [], [], [], [], [], []
    for i, (a, b) in enumerate(P):
        M.append(entry(i, i, base+i))
        Id.append(entry(i, i))
        B.append(entry(i, i, z=U[b] if a >= 0 else 0))
        T.append(entry(P.index((b, a)), i, z=braid(A[a], A[b], r) if a >= 0 else -30))
        for j in range(n):
            V.append(entry(i, j, index(r, i, j)))
            Vadj.append(entry(j, i, NV+index(r, i, j)))
    # V^* M V = M and V B V = B T B.
    return [(n, (Vadj, M, V, Id, M, Id)), (n, (V, B, V, B, T, B))]

def large_equation(r, U):
    J = [a for a in I if G ^ A[a] == r]
    L = {a:i for i,a in enumerate(J)}
    R = {a:i+len(J) for i,a in enumerate(J)}
    W = [(a,b,c,p) for a,b,c in product(I,repeat=3)
         for p in fusion(A[a],A[b]) if r in fusion(p,A[c])]
    n = 2*len(J) + len(W)
    pos = {word:i+2*len(J) for i,word in enumerate(W)}
    C, D, H = [], [], []
    for a in J:
        C.append(entry(L[a], L[a], z=U[a]))
        D.append(entry(R[a], R[a]))
        H.append(entry(L[a], R[a], z=braid(G,A[a],r)))
        H.append(entry(R[a], L[a], z=braid(G,A[a],r)))
    for a,b,c,p in W:
        H.append(entry(pos[b,a,c,p], pos[a,b,c,p], z=braid(A[a], A[b], p)))
    for q in LABELS:
        for a in I:
            if r not in fusion(A[a], q):
                continue
            # C acts on the first pair. D acts on the last pair after recoupling.
            left, right = [], []
            for b,c in PAIRS[q]:
                if b < 0:
                    left.append(R[a])
                    right.append([(L[a],0,0)])
                else:
                    left.append(pos[b,c,a,q])
                    right.append([(pos[a,b,c,p], *recouple(A[a],A[b],A[c],r,p,q))
                                  for p in fusion(A[a],A[b]) if r in fusion(p,A[c])])
            for i,j in product(range(len(left)),repeat=2):
                k = index(q,i,j)
                C.append(entry(left[i],left[j],k))
                for (u,e,f),(v,g,h) in product(right[i],right[j]):
                    D.append(entry(u,v,k,e+g,f+h))
    # C D C = D H D.
    return n, (C,D,C,D,H,D)

def check_rigidity(row):
    """Verify x V_{g,g} = zeta^{-15} directly modulo Phi_120."""
    den = row[0]
    require(not any(row[33:]), "unexpected h part of the rigidity coefficient")
    # x = phi^3 + phi (zeta^15 + zeta^-15)(zeta^6 + zeta^-6).
    phi = (12,-12)
    powers = list(product(phi,repeat=3)) + list(product(phi,(15,-15),(6,-6)))
    coeff = [0]*120
    for j,a in enumerate(row[1:33]):
        for triple in powers:
            coeff[(j+sum(triple)) % 120] += a
    coeff[-15] -= den
    # Phi_120 = X^32 + X^28 - X^20 - X^16 - X^12 + X^4 + 1.
    for j in reversed(range(32,120)):
        leading = coeff[j]
        for k,s in [(32,1),(28,1),(20,-1),(16,-1),(12,-1),(4,1),(0,1)]:
            coeff[j-32+k] -= s*leading
    require(not any(coeff), "incorrect rigidity coefficient")

def positive_metric(metric):
    """Rational enclosures from Machin's identity and alternating Taylor sums."""
    def atan_interval(n):
        x = Fraction(1,n)
        s = sum((-1)**i * x**(2*i+1)/(2*i+1) for i in range(20))
        return s, s+x**41/41
    l,u = atan_interval(5)
    m,v = atan_interval(239)
    pi0,pi1 = 16*l-4*v,16*u-4*m
    def cos_interval(j):
        x = pi0*j/60
        s = sum((-1)**i * x**(2*i)/factorial(2*i) for i in range(10))
        return s-(pi1-pi0)*j/60, s+x**20/factorial(20)
    bounds = [cos_interval(j) for j in range(1,16)]
    for row in metric:
        lo = row[1] + 2*sum(min(a*x,a*y) for a,(x,y) in zip(row[2:],bounds))
        require(lo > 0, "nonpositive metric constant")
        print("Metric parameter > %d/10000" % (lo*10000//row[0]))

def height(data):
    """Bound all conjugates of denominator-cleared equation differences."""
    V = data["V"]
    metric = data["metric"]
    require(len(V)==NV and len(metric)==3 and len(data["U"])==6, "certificate dimensions")
    for rows,n in ((V,65),(metric,17)):
        require(all(len(t)==n and t[0]>0 and all(type(x) is int for x in t) for t in rows),
                "coefficient format")
    require(all(type(x) is int for x in data["U"]), "U exponents")
    check_rigidity(V[OFF[G]])
    def bound(rows):
        d = lcm(*(t[0] for t in rows))
        h = max([d]+[2*sum(map(abs,t[1:]))*(d//t[0]) for t in rows])
        return d,h
    d,m = bound(V)
    e,k = bound(metric)
    # In the metric formula every monomial has at most seven scalar factors,
    # excluding powers of phi of total degree <= 2 or one factor x.
    pent = 2 * 140**2 * (16*m)**3
    unit = (140*m*m + d*d) * 16*k**7
    print("Denominators:",d,e)
    print("Archimedean bounds:",pent,unit)
    positive_metric(metric)
    return d*e, max(pent,unit)

def split_primes(den):
    """Primes p with all 64 embeddings in F_p and 8 exactly dividing p-1."""
    for p in range(200000041,249999999,240):
        # 200000041 == 121 mod 240.
        if den % p == 0 or any(p % k == 0 for k in range(3,isqrt(p)+1,2)):
            continue
        for a in range(2,p):
            z = pow(a,(p-1)//120,p)
            if all(pow(z,k,p)!=1 for k in (24,40,60)):
                break
        require(pow(z,120,p)==1 and all(pow(z,k,p)!=1 for k in (24,40,60)), "bad root")
        pairs = []
        for j in range(120):
            if gcd(j,120)!=1:
                continue
            r = pow(z,j,p)
            phi = (pow(r,12,p)+pow(r,108,p)) % p
            u = pow(phi,((p-1)//8+1)//2,p)
            for k in range(8):
                h = u * pow(z,15*k,p) % p
                if h*h % p == phi:
                    pairs.append((r,h))
        if len(set(pairs))==64 and len(pairs)==64:
            yield p, pairs

def metric_values(rows,z,p):
    w = [pow(z,j,p) for j in range(120)]
    def real(t):
        return (t[1]+sum(k*(w[j]+w[-j]) for j,k in enumerate(t[2:],1))) * pow(t[0],-1,p) % p
    a,b,c = map(real, rows)
    phi = (w[12]+w[-12]) % p
    x = (phi**3+phi*(w[15]+w[-15])*(w[6]+w[-6])) % p
    k = [1,b,c]
    d = [1,phi,phi]
    # Clear denominators in each target block by the same positive scalar.
    for r in LABELS:
        for i,j in PAIRS[r]:
            if i < 0:
                value = x*b*c
            elif r < 2:
                if i < 3:
                    value = a*b*b*c*c*k[i]*k[j]
                else:
                    # kbar[i] = bc / k[i], without modular division.
                    kb = [b*c,c,b]
                    value = d[i-3]*d[j-3]*kb[i-3]*kb[j-3]
            else:
                i,j = min(i,j),max(i,j)-3
                value = d[j]*k[i]*[b*c,c,b][j]
            yield value % p

def write_input(data,path,den,limit):
    U = data["U"]
    tests = []
    for r in LABELS:
        tests.extend(small_equations(r,U))
        tests.append(large_equation(r,U))
    require([n for n,_ in tests]==[10,10,86,16,16,140,11,11,86,16,16,140], "matrix dimensions")
    print("Metric entries:",sum(n*n for n,_ in tests[::3]))
    print("Pentagon entries:",sum(n*n for i,(n,_) in enumerate(tests) if i%3))
    selected = []
    modulus = 1
    for p,pairs in split_primes(den):
        selected.append((p,pairs))
        modulus *= p
        if modulus > limit:
            break
    require(modulus > limit, "too few split primes")
    print("Number of primes:",len(selected),"product:",modulus,flush=True)
    with path.open("w") as f:
        print(len(tests),file=f)
        for n,mats in tests:
            print(n,file=f)
            for mat in mats:
                print(len(mat),file=f)
                for term in mat:
                    print(*term,file=f)
        print(len(selected),file=f)
        for p,pairs in selected:
            print(p,file=f)
            for row in data["V"]:
                inv = pow(row[0],-1,p)
                print(*(t*inv%p for t in row[1:]),file=f)
            for z,h in pairs:
                print(z,h,*metric_values(data["metric"],z,p),file=f)

    return [p for p,_ in selected]

def run():
    data = json.loads((HERE/"he40.json").read_text())
    den,limit = height(data)
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"input.txt"
        exe = Path(tmp)/"products"
        primes = write_input(data,path,den,limit)
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3",str(HERE/"he40.cc"),"-o",str(exe)],check=True)
        with path.open("r") as f:
            result = subprocess.run([str(exe)], stdin=f, stdout=subprocess.PIPE,
                                    check=True, text=True)
            require(result.stdout.splitlines() == [
                "Prime %d: 64 embeddings checked." % p for p in primes
            ], "incomplete modular verification")
    print("Verified the exact metric, rigidity coefficient and both pentagon families.")

if __name__ == "__main__":
    run()

