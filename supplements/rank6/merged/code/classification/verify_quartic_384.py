"""The Tr(D)=384 quartic packet, verified with exact integral Gram and trace tests."""
from itertools import product, combinations_with_replacement
from math import isqrt
import sympy as s

# Multiplication by t=zeta_16+zeta_16^-1, with t^4=4t^2-2.
T=s.Matrix([[0,0,0,-2],[1,0,0,0],[0,1,0,4],[0,0,1,0]])
powers=[T**i for i in range(4)]
I=powers[0]
def dimension(t):
    return -32*I-16*t+64*t**2+32*t**3
D=dimension(T)
assert D.charpoly().all_coeffs()==[1,-384,9216,-65536,131072]
p=D.inv()
G=s.Matrix(4,4,lambda i,j:s.trace(p*powers[i]*powers[j]))
H=G.inv()
assert H==s.Matrix([[8,4,-8,-4],[4,8,-4,-4],[-8,-4,12,6],[-4,-4,6,4]])
images=[T**3-3*T,-T,3*T-T**3]
L=s.Matrix(3,4,lambda i,j:s.trace((dimension(images[i]).inv()-p)*powers[j]))
assert 2*L==s.Matrix([[0,0,2,-1],[0,1,0,2],[0,1,2,3]])
den=s.ilcm(*(c.q for c in G))
GG=[[int(den*G[i,j]) for j in range(4)] for i in range(4)]
functions=[[int(z) for z in (2*L).row(i)] for i in range(3)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
coords=[]
unit=(1,0,0,0)
bounds=[isqrt(int(H[i,i])) for i in range(4)]
for v in product(*(range(-b,b+1) for b in bounds)):
    if dot(v,[dot(row,v) for row in GG])>den:continue
    if any(dot(row,v)<0 or dot(row,v)%2 for row in functions):continue
    if v==(0,0,0,0) or v==(-1,0,0,0):continue
    coords.append(v)
assert len(coords)==6
survivors=[]
for rows in combinations_with_replacement(coords,5):
    full=[unit,*rows]
    if all(sum(v[i]*v[j] for v in full)==H[i,j] for i in range(4) for j in range(i+1)):
        survivors.append(tuple(sorted(full)))
a=(0,2,1,0); b=(-2,-2,3,2); c=(-1,0,1,0)
assert survivors==[tuple(sorted((unit,unit,c,c,a,b)))]
assert dot(functions[2],a)==4
assert (T**2+2*T)**2==-2*I+8*T**2+4*T**3
print("875 coordinate vectors, six nonzero positive candidates, one dimension multiset, nu3(y)=2.")
