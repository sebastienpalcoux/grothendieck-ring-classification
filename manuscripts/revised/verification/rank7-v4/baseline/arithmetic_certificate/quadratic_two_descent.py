"""Fields for q_two.py, plus an optional rational-dimension cross-check.
The argument in the text does not require enumeration in this case.
"""
from fractions import Fraction as Q
from uniform_quadratic import fields, divisors, square

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def conductors():
    for F in fields():
        if F.c >= 64:
            break
        cap = (1/F.rho[1]+1/F.rho[2])/F.c
        if cap >= Q(1,16):
            assert F.c <= 33
            yield F


def verify():
    # E=k<680 by t=2/k>1/340 applied to the split sphericalization.
    # The two nonrational pairs are D=k P_n/q and H=k P_i/l, n>i.
    totals = [0,0,0]
    rows = []
    for F in conductors():
        c,B,C,T=F.c,F.B,F.C,F.T
        for k in range(c,680):
            if 2*k % c:
                continue
            pairs = [(n,q) for n in range(1,len(T)) if T[n]<680**2
                     for q in divisors(k) if q%B[n]==0 and q*C[n]<k
                     and B[n]*C[n]*(k//q)%c==0]
            for n,q in pairs:
                for i,l in pairs:
                    h = k-2-l*C[i]-q*C[n]
                    if i>=n or h<=0 or k%h or k//h<4:
                        continue
                    if c*(F.energy(n,q)+F.energy(i,l))>F.b*k*k:
                        continue
                    totals[0]+=1
                    if (F.f[n]*q+F.f[i]*l)%k:
                        continue
                    totals[1]+=1
                    if not square(B[n]*B[i]*c*(k//h)):
                        continue
                    totals[2]+=1
                    rows.append((c,k,n,i,q,l,k//h))
                    # Disjointness requires a deficit on the H-pair.
                    assert c in (5,8,12) and i==1
    assert totals == [26,4,1]
    assert rows == [(5,120,4,1,4,60,4)]
    print("Two moving pairs, rational E", totals, rows, "no exception")


if __name__ == "__main__":
    assert [F.c for F in conductors()] == [5,8,12,13,17,21,24,28,29,33]
    verify()

