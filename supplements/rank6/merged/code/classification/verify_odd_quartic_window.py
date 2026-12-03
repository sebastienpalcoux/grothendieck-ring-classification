"""Exhaust positive quartic d-number polynomials in the odd-exponent window."""
from math import isqrt
from sympy import factorint

def disc(t,b,c,n):
    # classical monic quartic via the two invariants I,J
    I=b*b-3*t*c+12*n
    J=72*b*n+9*t*b*c-27*c*c-27*t*t*n-2*b**3
    return (4*I**3-J**2)//27
def enum():
  for ell,k in [(5,3),(15,9),(27,17)]:
    # Largest reciprocal lies below 1/303; other 3 conjugates of D are <11,20,11.
    # positive roots alpha_i = D_i/ell.
    maximums = [400,11,20,11]
    Nmax=400*11*20*11//ell**4
    tmax=sum(maximums)//ell
    bmax=sum(v*w for i,v in enumerate(maximums) for w in maximums[:i])//ell**2
    out=[]
    for n in range(1,Nmax+1,2):
      fact=factorint(n)
      if any(ex%(4 if p not in (3,5) else 2 if p==3 else 1) for p,ex in fact.items()):continue
      if (n*ell**4) % 1125:continue
      c=k*n
      for t in range(303//ell,tmax+1):
        for b in range(1,bmax+1):
          # d-number divisibility for quartic alpha
          if t**4%n or b**4%n**2 or c**4%n**3:continue
          # Necessary for four positive roots: normalized coefficient log-concavity.
          if 3*t*t<8*b or 4*b*b<9*t*c or 3*c*c<8*b*n:continue
          d=disc(t,b,c,n)
          # power basis index in K.
          if d<=0 or d%1125:continue
          q=d//1125
          if isqrt(q)**2!=q:continue
          out.append((t,b,c,n))
    expected = {5:[(72,234,243,81)],15:[(24,26,9,1)],27:[]}
    assert out == expected[ell]
    print(ell, (Nmax,tmax,bmax), out)
    yield ell,out
if __name__=='__main__':
  list(enum())
