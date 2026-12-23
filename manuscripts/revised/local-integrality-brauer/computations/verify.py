#!/usr/bin/env python3
"""Exact independent checks for Local integrality and Brauer contributions.

Run with Python >= 3.10 (standard library only). No GAP, internet, or floats.
Every character value is in Z[z]/Phi_E for E=exp(G). Matrices S and W are
stored with common denominator |G|. No character tables of *doubles*, modular
decomposition data, block labels or graph data are supplied as input.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, lcm
from pathlib import Path
import argparse
import json

if not __debug__:
    raise SystemExit("Checks require ordinary Python, without -O.")


def vp(n, p):
    assert n > 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def crt(n, p):
    """1 in the p-part of Z/n, zero in every complementary component."""
    a = p ** vp(n, p)
    b = n // a
    return b * pow(b, -1, a) % n if a > 1 else 0


def strip(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return tuple(a)


def divrem(a, b, p=0):
    """Ascending powers, b monic, optionally reduced over F_p."""
    a = list(strip(a))
    assert b[-1] == 1
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and a != [0]:
        j = len(a) - len(b)
        q[j] = a[-1]
        for i, c in enumerate(b):
            a[i+j] -= q[j] * c
            if p:
                a[i+j] %= p
        a = list(strip(a))
    return strip(q), tuple(a)


@cache
def phi(n):
    a = (-1,) + (0,) * (n - 1) + (1,)
    for d in range(1, n):
        if n % d == 0:
            a, r = divrem(a, phi(d))
            assert r == (0,)
    return a


@cache
def place(n, p):
    """One irreducible factor of Phi_(n_p') mod p, by trial division.

    The first monic divisor of the smallest positive degree is irreducible.
    The chosen residue field sends zeta_n to the class of X in this quotient.
    """
    m = n // p**vp(n, p)
    f = tuple(c % p for c in phi(m))
    for d in range(1, (len(f)-1)//2+1):
        for coeffs in product(range(p), repeat=d):
            if not coeffs[0]:
                continue
            h = coeffs + (1,)
            if divrem(f, h, p)[1] == (0,):
                return h
    return f


class Cyclo:
    """Elements are tuples of integers in the cyclotomic power basis."""
    def __init__(self, n):
        self.n, self.mod = n, phi(n)
        self.d = d = len(self.mod) - 1
        self.zero = (0,) * d
        self.one = (1,) + (0,) * (d-1)
        self.roots = []
        a = self.one
        for _ in range(n):
            self.roots.append(a)
            v = (0,) + a[:-1]
            a = tuple(x-a[-1]*c for x, c in zip(v, self.mod))
        assert a == self.one and len(set(self.roots)) == n

    def z(self, k):
        return self.roots[k % self.n]

    @cache
    def scale(self, k, a):
        if k == 1:
            return a
        return tuple(k*x for x in a)

    def num(self, k):
        return self.scale(k, self.one)

    @cache
    def div(self, a, k):
        assert k > 0 and all(x % k == 0 for x in a), (a, k)
        return tuple(x//k for x in a)

    @cache
    def add(self, a, b):
        return tuple(x+y for x, y in zip(a,b))

    def sum(self, it):
        v = self.zero
        for a in it:
            v = self.add(v,a)
        return v

    @cache
    def mul(self, a, b):
        if a == self.zero or b == self.zero:
            return self.zero
        if not any(a[1:]):
            return self.scale(a[0],b)
        if not any(b[1:]):
            return self.scale(b[0],a)
        return self.sum(self.scale(x*y, self.z(i+j))
                        for i,x in enumerate(a) if x for j,y in enumerate(b) if y)

    @cache
    def bar(self, a):
        return self.sum(self.scale(x, self.z(-i)) for i,x in enumerate(a) if x)

    @cache
    def red(self, a, p):
        return divrem(tuple(x % p for x in a),place(self.n,p),p)[1]

    def local(self, a, den, p):
        """Integral representative of a/den modulo the chosen place.

        In all calls integrality holds at *every* place over p, so division
        by den_p is coefficientwise in the integral cyclotomic power basis.
        """
        pp = p**vp(den,p)
        return self.scale(pow(den//pp,-1,p), self.div(a,pp))


def identity(n):
    return tuple(range(n))


def compose(x,y):
    return tuple(x[j] for j in y)


def cycle(n, *entries):
    x = list(range(n))
    for i,j in zip(entries,entries[1:]+entries[:1]):
        x[i] = j
    return tuple(x)


@cache
def inv(x):
    return tuple(x.index(j) for j in range(len(x)))


@cache
def power(x,j):
    v = identity(len(x))
    for _ in range(j % order(x)):
        v = compose(v,x)
    return v


@cache
def order(x):
    v = identity(len(x))
    a = x
    j = 1
    while a != v:
        j += 1
        a = compose(a,x)
    return j


@cache
def sign(x):
    return (-1)**sum(u>v for i,u in enumerate(x) for v in x[i+1:])


def cname(x):
    rest = set(range(len(x)))
    parts = []
    while rest:
        i = min(rest)
        part = []
        while i in rest:
            rest.remove(i)
            part.append(str(i+1))
            i = x[i]
        if len(part)>1:
            sep="," if len(x)>=10 else ""
            parts.append("("+sep.join(part)+")")
    return "".join(parts) or "1"


def closure(gens):
    e = identity(len(gens[0]))
    H, todo = {e},[e]
    while todo:
        x = todo.pop()
        for g in gens:
            y = compose(x,g)
            if y not in H:
                H.add(y)
                todo.append(y)
    return tuple(sorted(H))


@cache
def conj(t,x):
    return compose(compose(t,x),inv(t))


@cache
def cent(H,x):
    return tuple(y for y in H if conj(y,x)==x)


def normalizer(H,D):
    return tuple(t for t in H if all(conj(t,x) in D for x in D))


def classes(H):
    """Chosen representatives, class members, and conjugators from the reps."""
    def key(x):
        return (order(x),sum(i!=j for i,j in enumerate(x)),x if len(x)>=10 else cname(x))
    reps, members, where, by = [],{}, {},{}
    for x in sorted(H,key=key):
        if x not in where:
            reps.append(x)
            members[x] = []
            for t in H:
                y = conj(t,x)
                if y not in where:
                    members[x].append(y)
                    where[y], by[y] = x,t
    return reps,members,where,by


def generators(name):
    if name=="2T":
        # Q8 acts by left multiplication on +/-1,+/-i,+/-j,+/-k.
        # (1+i+j+k)/2 conjugates i->j->k->i.
        a=(2,3,1,0,6,7,5,4)
        b=(4,5,7,6,1,0,2,3)
        t=(0,1,4,5,6,7,2,3)
        assert order(a)==order(b)==4 and power(a,2)==power(b,2)
        assert conj(t,a)==b and conj(t,b)==compose(a,b)
        return [a,b,t]
    n = int(name[1:])
    if name.startswith("D"):
        n //= 2   # D8 has order 8.
        return [cycle(n,*range(n)), tuple(-j % n for j in range(n))]
    if name.startswith("C"):
        return [cycle(n,*range(n))]
    if name.startswith("A"):
        return [cycle(n,0,1,i) for i in range(2,n)]
    if name.startswith("S"):
        return [cycle(n,0,1),cycle(n,*range(n))]
    raise ValueError(name)


def characters(H,K):
    """Ordinary character formulas; values supplied on *all* elements.

    Standard permutation characters and their exterior/symmetric squares
    handle S_n. Other cases are cyclic, elementary abelian of order 4,
    dihedral, A4, A5, C2 x S3, C5 semidirect C4, and 2T. Tables are checked below.
    """
    n,e = len(H),H[0]
    m = max(map(order,H))
    r = min(x for x in H if order(x)==m)
    if n==m:
        return {f"z{j}":{power(r,i):K.z(i*j*K.n//n) for i in range(n)}
                for j in range(n)}
    if n==4 and m==2:
        a,b = H[1:3]
        return {f"l{i}{j}":{compose(power(a,s),power(b,t)):K.num((-1)**(i*s+j*t))
                              for s,t in product(range(2),repeat=2)}
                for i,j in product(range(2),repeat=2)}
    if n==2*m and (n in (8,10,16,30) or (n==6 and sum(any(x[i]!=i for x in H) for i in e)!=3)):
        rotations = {power(r,i):i for i in range(m)}
        t = min(x for x in H if x not in rotations)
        assert order(t)==2 and conj(t,r)==inv(r)
        coords = {compose(power(r,i),power(t,j)):(i,j)
                  for i in range(m) for j in (0,1)}
        out = {f"l{a}{b}":{x:K.num((-1)**(a*i+b*j)) for x,(i,j) in coords.items()}
               for a,b in product(range(1+(m%2==0)),range(2))}
        for a in range(1,(m+1)//2):
            out[f"rho{a}"] = {x: K.zero if j else
                    K.add(K.z(a*i*K.n//m), K.z(-a*i*K.n//m)) for x,(i,j) in coords.items()}
        return out
    if n==12 and m==3:   # A4
        V = [x for x in H if order(x)<=2]
        coset = {compose(v,power(r,j)):j for j in range(3) for v in V}
        out = {f"z{a}":{x:K.z(a*j*K.n//3) for x,j in coset.items()} for a in range(3)}
        out["std"] = {x:K.num({1:3,2:-1,3:0}[order(x)]) for x in H}
        return out
    if n==20 and m==5:   # normalizer of a 5-cycle in S5
        t = next(x for x in H if order(x)==4)
        coset = {compose(power(r,i),power(t,j)):j for i in range(5) for j in range(4)}
        out = {f"z{a}":{x:K.z(a*j*K.n//4) for x,j in coset.items()} for a in range(4)}
        out["std"] = {x:K.num(sum(x[i]==i for i in e)-1) for x in H}
        return out
    if n==60 and m==5:   # A5
        R = {conj(t,r) for t in H}
        assert len(R)==12 and power(r,2) not in R
        out = {"1":{x:K.one for x in H},
               "4":{x:K.num({1:4,2:0,3:1,5:-1}[order(x)]) for x in H},
               "5":{x:K.num({1:5,2:1,3:-1,5:0}[order(x)]) for x in H}}
        for j in (1,2):
            def val(x):
                if order(x)!=5:
                    return K.num({1:3,2:-1,3:0}[order(x)])
                a = (j if x in R else 3-j)*K.n//5
                return K.sum([K.one,K.z(a),K.z(-a)])
            out[f"3_{j}"] = {x:val(x) for x in H}
        return out
    if n==12 and m==6:   # disjoint S2 x S3 in S5
        pair = [i for i in e if len({x[i] for x in H})==2]
        assert len(pair)==2
        complement = [i for i in e if i not in pair and any(x[i]!=i for x in H)]
        assert len(complement)==3
        a = {x:(1 if x[pair[0]]==pair[0] else -1) for x in H}
        b = {x:sign(x)*a[x] for x in H}
        std = {x:sum(x[i]==i for i in complement)-1 for x in H}
        return {f"{j}x{lab}":{x:K.num(a[x]**j*v[x]) for x in H} for j in (0,1)
                for lab,v in (("1",{x:1 for x in H}),("sgn",b),("std",std))}
    if n==24 and m==6:   # binary tetrahedral group, Q8 semidirect C3
        Q=[x for x in H if order(x) in (1,2,4)]
        t=next(x for x in H if order(x)==3)
        coset={compose(x,power(t,j)):j for x in Q for j in range(3)}
        assert len(coset)==24
        out={f"z{a}":{x:K.z(a*j*K.n//3) for x,j in coset.items()} for a in range(3)}
        out["std"]={x:K.num({1:3,2:3,3:0,4:-1,6:0}[order(x)]) for x in H}
        for a in range(3):
            out[f"V{a}"]={x:K.scale({1:2,2:-2,3:-1,4:0,6:1}[order(x)],out[f"z{a}"][x])
                         for x in H}
        return out
    if n in (6,24,120):
        d = {6:3,24:4,120:5}[n]
        active = [i for i in e if any(x[i]!=i for x in H)]
        assert len(active)==d
        row = {x:sum(x[i]==i for i in active)-1 for x in H}
        out = {"1":{x:1 for x in H},"sgn":{x:sign(x) for x in H},"std":row}
        if d>=4:
            out["sgn.std"] = {x:row[x]*sign(x) for x in H}
            out["sym"] = {x:(row[x]**2+row[power(x,2)])//2-1-row[x] for x in H}
        if d==5:
            out["sgn.sym"] = {x:out["sym"][x]*sign(x) for x in H}
            out["alt"] = {x:(row[x]**2-row[power(x,2)])//2 for x in H}
        return {a:{x:K.num(v[x]) for x in H} for a,v in out.items()}
    raise ValueError(("No table for",n,m,[cname(x) for x in H]))


def fibers(items, key):
    d = {}
    for x in items:
        d.setdefault(key(x), []).append(x)
    return tuple(tuple(xs) for xs in d.values())


def parts(X):
    return frozenset(frozenset(v) for v in X)


def sylow(H,p):
    size = p**vp(len(H),p)
    D = H[:1]
    while len(D)<size:
        t = next(x for x in normalizer(H,D) if x not in D and order(x)==p**vp(order(x),p))
        D = closure([*D,t])
    assert len(D)==size and set(D)<=set(H)
    return D


class Ordinary:
    def __init__(self,H,K):
        self.H,self.K=H,K
        self.reps,self.cl,self.rep,self.by = classes(H)
        self.X = characters(H,K)
        self.deg = {a:chi[H[0]][0] for a,chi in self.X.items()}
        assert len(self.X)==len(self.reps) and sum(d*d for d in self.deg.values())==len(H)
        self.omega = {}
        for a,chi in self.X.items():
            assert all(chi[x]==chi[self.rep[x]]==K.bar(chi[inv(x)]) for x in H)
            for b,psi in self.X.items():
                assert K.sum(K.mul(chi[x],K.bar(psi[x])) for x in H)==K.num(len(H)*(a==b))
            self.omega[a] = {x: K.div(K.scale(len(self.cl[x]),chi[x]),self.deg[a])
                             for x in self.reps}

    @cache
    def blocks(self,p):
        return fibers(self.X,lambda a:tuple(self.K.red(v,p) for v in self.omega[a].values()))

    @cache
    def idem(self,b,p):
        H,K = self.H,self.K
        def coeff(x):
            v = K.sum(K.scale(self.deg[a],K.bar(self.X[a][x])) for a in b)
            return K.local(v,len(H),p)
        return {x:coeff(x) for x in H}

    def acts(self,coeffs,a,p):
        K=self.K
        v = K.sum(K.mul(self.omega[a][x],coeffs[x]) for x in self.reps)
        w = K.red(v,p)
        assert w in ((0,),(1,))
        return w==(1,)

    @cache
    def defect_group(self,b,p):
        # Br_Q(b) is nonzero iff some element of supp(b mod p) centralizes Q.
        H,K = self.H,self.K
        supp = [r for r,c in self.idem(b,p).items() if K.red(c,p)!=(0,)]
        r = max(supp,key=lambda x:vp(len(cent(H,x)),p))
        D = sylow(cent(H,r),p)
        assert max(vp(len(H)//self.deg[a],p) for a in b)==vp(len(D),p)
        return D


def adjoint(A,K):
    return [[K.bar(v) for v in col] for col in zip(*A)]


def mm(A,B,K):
    assert len(A[0])==len(B)
    BT=list(zip(*B))
    return [[K.sum(K.mul(x,y) for x,y in zip(row,col) if x!=K.zero and y!=K.zero)
             for col in BT] for row in A]


def scalar(A,m,K):
    return [[K.scale(m,x) for x in row] for row in A]


def check_unitary(A,n,K):
    r=len(A)
    assert mm(A,adjoint(A,K),K)==[[K.num((i==j)*n*n) for i in range(r)] for j in range(r)]


def components(A,K):
    free=set(range(len(A)))
    groups=[]
    while free:
        todo=[min(free)]
        comp=set()
        while todo:
            i=todo.pop()
            if i not in free:
                continue
            comp.add(i)
            free.remove(i)
            todo.extend(j for j in free if A[i][j]!=K.zero or A[j][i]!=K.zero)
        groups.append(sorted(comp))
    return groups


class Double:
    def __init__(self,name):
        self.name=name
        G=self.G=closure(generators(name))
        self.n=len(G)
        E=self.E=lcm(*map(order,G))
        K=self.K=Cyclo(E)
        self.reps,self.cl,self.rep,self.by=classes(G)
        self.tables={x:self.ordinary(cent(G,x)) for x in self.reps}
        self.lab=[(x,a) for x in self.reps for a in self.tables[x].X]
        self.names=[cname(x)+"|"+a for x,a in self.lab]
        self.r=len(self.lab)
        self.I=list(range(self.r))
        self.dims=[len(self.cl[x])*self.tables[x].deg[a] for x,a in self.lab]
        self.tw=[K.roots.index(K.div(self.tables[x].X[a][x],self.tables[x].deg[a]))
                 for x,a in self.lab]
        assert sum(d**2 for d in self.dims)==self.n**2 and gcd(E,*self.tw)==1
        # Global S from the standard double character sum with both
        # entries conjugated. No local action is used here.
        self.S=self.global_s()
        assert self.S[0]==[K.num(d) for d in self.dims]
        check_unitary(self.S,self.n,K)
        assert self.S==list(map(list,zip(*self.S)))
        assert self.S==self.action(1)
        ST=[[K.mul(x,K.z(j)) for x,j in zip(row,self.tw)] for row in self.S]
        assert mm(mm(ST,ST,K),ST,K)==scalar(mm(self.S,self.S,K),self.n,K)
        self.chars=[[K.div(v,self.dims[j]) for j,v in enumerate(row)] for row in self.S]

    @cache
    def ordinary(self,H):
        return Ordinary(H,self.K)

    def global_s(self):
        K=self.K
        def entry(g,a,h,b):
            L,R=self.tables[g],self.tables[h]
            v=K.sum(K.mul(L.X[a][conj(t,h)],R.X[b][conj(inv(t),g)])
                    for t in self.G if conj(t,h) in L.H)
            return K.div(K.scale(self.n,K.bar(v)),len(L.H)*len(R.H))
        return [[entry(g,a,h,b) for h,b in self.lab] for g,a in self.lab]

    def action(self,e):
        """n times the torus matrix, using g^e=g_p for the local word."""
        K=self.K
        T=self.tables
        def entry(g,a,h,b):
            row=T[g].X[a]
            col=T[h].X[b]
            v=K.zero
            gp=power(g,e)
            gs=power(g,1-e)
            for y in T[g].H:
                x=compose(gs,power(y,e))
                if self.rep[x]!=h:
                    continue
                z=compose(power(y,1-e),inv(gp))
                v=K.add(v,K.mul(K.bar(row[y]),col[conj(inv(self.by[x]),z)]))
            return K.scale(len(self.cl[g]),v)
        return [[entry(g,a,h,b) for h,b in self.lab] for g,a in self.lab]

    def lower(self,m):
        """n^2 times S T^m S^-1."""
        K=self.K
        A=[[K.mul(v,K.z(m*e)) for v,e in zip(row,self.tw)] for row in self.S]
        return mm(A,adjoint(self.S,K),K)

    def word(self,e):
        """n times T^-e S T^-e S^-1 T^-e for the CRT idempotent e."""
        K=self.K
        return [[K.div(K.mul(x,K.z(-e*(self.tw[i]+self.tw[j]))),self.n)
                 for j,x in enumerate(row)] for i,row in enumerate(self.lower(-e))]

    def bonnafe(self,p):
        # Computed solely from ordinary central characters and central
        # idempotents. There is no use of S, T, or W in this function.
        key={}
        e=crt(self.E,p)
        for g in self.reps:
            s0=power(g,1-e)
            s,t=self.rep[s0],self.by[s0]
            H,L=self.tables[s],self.tables[g]
            pieces={}
            for b in H.blocks(p):
                eb=H.idem(b,p)
                # Transfer the block to C_G(s0), then restrict coefficients
                # to C_G(g). This is the Brauer image at <g_p>.
                pieces[b]={z:eb[conj(inv(t),z)] for z in L.H}
            for a in L.X:
                b,=[b for b,c in pieces.items() if L.acts(c,a,p)]
                key[g,a]=(s,b)
        return {key[self.lab[group[0]]]:group for group in
                fibers(self.I,lambda i:key[self.lab[i]])}

    def sections(self,W,p):
        # All row slices at p-regular fluxes, including every mixed
        # projection J_u J_u^* and J_u^* J_u in the text.
        K,n,e=self.K,self.n,crt(self.E,p)
        count=0
        for s in self.reps:
            if order(s)%p==0:
                continue
            H=self.tables[s]
            rows=[i for i in self.I if self.lab[i][0]==s]
            cands=[g for g in self.reps if self.rep[power(g,1-e)]==s]
            u_reps=set()
            for g in cands:
                L=self.tables[g]
                cols=[i for i in self.I if self.lab[i][0]==g]
                t=self.by[power(g,1-e)]
                u=conj(inv(t),power(g,e))
                assert u in H.H and len(cent(H.H,u))==len(L.H)
                assert H.rep[u] not in u_reps
                u_reps.add(H.rep[u])
                J=[[W[i][j] for j in cols] for i in rows]
                regs=[z for z in L.H if order(z)%p]
                direct=[[K.scale(n//len(L.H),
                            K.sum(K.mul(K.bar(chi[compose(u,conj(inv(t),z))]),psi[z])
                                  for z in regs))
                         for psi in L.X.values()] for chi in H.X.values()]
                assert direct==J
                def gram(T,X):
                    return [[K.scale(n//len(T.H),K.sum(K.mul(K.bar(a[x]),b[x]) for x in X))
                             for b in T.X.values()] for a in T.X.values()]
                R=gram(L,regs)
                Q=gram(H,[x for x in H.H if H.rep[power(x,e)]==H.rep[u]])
                assert mm(adjoint(J,K),J,K)==scalar(R,n,K)
                assert mm(J,adjoint(J,K),K)==scalar(Q,n,K)
                assert K.sum(R[i][i] for i in range(len(R)))==K.num(n*len({L.rep[z] for z in regs}))
                if s==g:
                    assert J==R
                    assert parts(components(J,K))==parts(
                        [tuple(list(H.X).index(a) for a in b) for b in H.blocks(p)])
                count+=1
            assert u_reps=={x for x in H.reps if order(x)==p**vp(order(x),p)}
        assert count==len(self.reps)
        return count

    def correspondent(self,H,b,D,p):
        M=self.ordinary(normalizer(H.H,D))
        K=self.K
        eb=H.idem(b,p)
        def match(c):
            ec=M.idem(c,p)
            return all(K.red(ec[x],p)==(K.red(eb[x],p) if all(conj(t,x)==x for t in D)
                                         else (0,)) for x in M.H)
        bp, = [c for c in M.blocks(p) if match(c)]
        assert M.defect_group(bp,p)==D
        return M,bp

    def hist(self,H,b,p,d):
        counts=Counter()
        eb=H.idem(b,p)
        for u in H.reps:
            if order(u)!=p**vp(order(u),p):
                continue
            L=self.ordinary(cent(H.H,u))
            for a in L.X:
                if L.acts(eb,a,p):
                    height=d-vp(len(L.H)//L.deg[a],p)
                    assert height>=0
                    counts[height]+=1
        return counts

    def compare(self,H,b,p,D,hist):
        K=self.K
        M,bp=self.correspondent(H,b,D,p)
        d=vp(len(D),p)
        assert hist==self.hist(H,b,p,d)
        other=self.hist(M,bp,p,d)
        # Count over M-orbits on Z(D) and the full-defect local blocks.
        ZD=[u for u in D if all(conj(t,u)==u for t in D)]
        summands=[]
        for u in M.reps:
            if u not in ZD:
                continue
            L=self.ordinary(cent(H.H,u))
            for c in L.blocks(p):
                if not L.acts(H.idem(b,p),c[0],p):
                    continue
                ec=L.idem(c,p)
                if not any(K.red(ec[r],p)!=(0,) and all(conj(t,r)==r for t in D) for r in L.H):
                    continue
                assert len(L.defect_group(c,p))==len(D)
                R,cp=self.correspondent(L,c,D,p)
                assert R.H==cent(M.H,u) and R.acts(M.idem(bp,p),cp[0],p)
                top=sum(vp(len(L.H)//L.deg[a],p)==d for a in c)
                tp=sum(vp(len(R.H)//R.deg[a],p)==d for a in cp)
                assert top==tp
                summands.append([cname(u),list(c),top,tp])
        assert sum(v[2] for v in summands)==hist[0]
        assert sum(v[3] for v in summands)==other[0]
        return dict(normalizer_in_H=len(M.H),ordinary_correspondent=list(bp),
                    normalizer_heights=dict(sorted(other.items())),top_terms=summands)

    def verify(self,p):
        K,n,E,I=self.K,self.n,self.E,self.I
        e=crt(E,p)
        W=self.word(e)
        assert W==self.action(e)
        assert W==list(map(list,zip(*W)))
        check_unitary(W,n,K)
        assert mm(W,self.word(1-e),K)==scalar(self.S,n,K)
        # Check integrality at every p-place for a generating lower
        # unipotent. All b divisible by E_p follow by taking powers.
        pp=p**vp(E,p)
        assert all(all(x%(p**(2*vp(n,p)))==0 for x in v)
                   for row in self.lower(pp) for v in row)
        R=self.bonnafe(p)
        classes1=fibers(I,lambda i:tuple(K.red(self.chars[j][i],p) for j in I))
        assert parts(components(W,K))==parts(R.values())==parts(classes1)
        nsec=self.sections(W,p)
        rec=[]
        for (s,b),B in R.items():
            H=self.tables[s]
            D=H.defect_group(b,p)
            d=vp(len(D),p)
            exponent=lcm(*map(order,D))
            delta={i:vp(n//self.dims[i],p) for i in B}
            assert d==max(delta.values())
            hist=Counter(d-w for w in delta.values())
            assert (len(hist)==1)==all(conj(x,y)==y for x in D for y in D)
            assert len({((1-e)*self.tw[i])%E for i in B})==1
            assert lcm(*(E//gcd(E,e*self.tw[i]) for i in B))==exponent
            assert (d==0)==(len(B)==1)
            # Exact equality cases in the height-zero denominator bound.
            reductions={tuple(K.red(K.local(W[i][j],self.dims[j],p),p) for i in I)
                        for j in B}
            col,=reductions
            assert [i for i in I if col[i]!=(0,)]==[i for i in B if delta[i]==d]
            # Check each ordinary local block, containment and the height split.
            for i in B:
                g,a=self.lab[i]
                L=self.tables[g]
                c,=[c for c in L.blocks(p) if a in c]
                Q=L.defect_group(c,p)
                r=vp(len(Q),p)
                assert r>=delta[i] and r<=d
                assert power(g,e) in Q
                t=self.by[power(g,1-e)]
                assert any(all(conj(compose(h,inv(t)),x) in D for x in Q) for h in H.H)
            info=self.compare(H,b,p,D,hist)
            info.update(further_checks(self,p,W,B,H,b,D,delta,info))
            rec.append(dict(s=cname(s),ordinary_block=list(b),indices=list(B),
                            H_order=len(H.H),defect_group=[cname(x) for x in D],
                            defect=d,exponent=exponent,heights=dict(sorted(hist.items())),**info))
        facts=dict(prime=p,crt=e,place=place(E,p),sections=nsec,blocks=rec)
        return facts,W



@cache
def subgroups(D):
    """All subgroups by adjoining generators. Here |D| is at most 16."""
    out={D[:1]}
    todo=list(out)
    while todo:
        H=todo.pop()
        for x in D:
            if x not in H:
                L=closure([*H,x])
                if L not in out:
                    out.add(L)
                    todo.append(L)
    return sorted(out,key=lambda r:(len(r),r))


def derived(D):
    return closure(tuple(compose(conj(y,x),inv(x)) for x in D for y in D))


def order_mod(u,F):
    return next(k for k in range(1,order(u)+1) if power(u,k) in F)


def nilpotent_test(M,H,b,D,p):
    """Check N_H(Q,c)/C_H(Q) for every b-Brauer pair with Q <= D."""
    K=M.K
    for Q in subgroups(D):
        C=tuple(x for x in H.H if all(conj(t,x)==x for t in Q))
        L=M.ordinary(C)
        for c in L.blocks(p):
            if not L.acts(H.idem(b,p),c[0],p):
                continue
            ec=L.idem(c,p)
            stab=[t for t in normalizer(H.H,Q) if
                  all(K.red(ec[conj(t,x)],p)==K.red(ec[x],p) for x in C)]
            index=len(stab)//len(C)
            if p**vp(index,p)!=index:
                return False
    return True


def cyc(D,u):
    return tuple(sorted(power(u,i) for i in range(order(u))))

def fusion_data(M,H,b,D,p):
    """Subpairs below a fixed maximal pair, via the normalizer chain in D."""
    K=M.K
    def find(Q):
        if Q in pairs:
            return pairs[Q]
        C=tuple(x for x in H.H if all(conj(y,x)==x for y in Q))
        L=M.ordinary(C)
        if Q==D:
            c=next(c for c in L.blocks(p) if L.acts(H.idem(b,p),c[0],p))
        else:
            T=normalizer(D,Q)
            assert len(T)>len(Q)
            R,a=find(T)
            # Apply the Brauer map only to T-invariant block idempotents.
            def admissible(c):
                ec=L.idem(c,p)
                return all(K.red(ec[conj(t,x)],p)==K.red(ec[x],p) for t in T for x in C) and R.acts(ec,a[0],p)
            c,=[c for c in L.blocks(p) if admissible(c)]
        assert L.acts(H.idem(b,p),c[0],p)
        pairs[Q]=(L,c)
        return L,c
    pairs={}
    # Two elements are fused iff their cyclic subpairs are H-conjugate.
    def params(u):
        L,c=find(cyc(D,u))
        return {x:K.red(a,p) for x,a in L.idem(c,p).items()}
    data={u:params(u) for u in D}
    def images(u):
        for t in H.H:
            v=conj(t,u)
            if v in data and all(data[u][x]==data[v][conj(t,x)] for x in data[u]):
                yield v
    eq={u:set(images(u)) for u in D}
    focal=closure(tuple(compose(inv(u),v) for u in D for v in eq[u]))
    fixed=[u for u in D if eq[u]=={u}]
    assert set(focal)<=set(D)
    assert all(eq[u]==eq[v] for u in D for v in eq[u])
    return focal,fixed,eq

def phase_group(M,W,B,p,top):
    """Diagonal maps of finite order preserving all column lines as a set.
    Normalise at row j.  Every candidate sends column j to some top column."""
    K=M.K
    j=top[0]
    A=[[W[x][y] for y in B] for x in B]
    AT=adjoint(A,K)
    pp=p**vp(M.E,p)
    # For p=2 and E odd all blocks are singletons. Otherwise all p-power
    # roots in Q(zeta_E) are exactly those in the following list.
    assert pp>1 or len(B)==1
    roots=[K.z(k*M.E//pp) for k in range(pp)]
    results={}
    for k in top:
        diag=[]
        for i in B:
            l=K.mul(W[j][j],W[i][k])
            r=K.mul(W[j][k],W[i][j])
            if l==K.zero:
                break
            x=next((n for n,t in enumerate(roots) if l==K.mul(r,t)),None)
            if x is None:
                break
            diag.append(x)
        if len(diag)!=len(B):
            continue
        T=mm(AT, [[K.mul(roots[z],v) for v in row] for z,row in zip(diag,A)], K)
        perm=[[i for i,v in enumerate(row) if v!=K.zero] for row in zip(*T)]
        if all(len(x)==1 for x in perm):
            pi=[B[x[0]] for x in perm]
            assert sorted(pi)==sorted(B) and pi[B.index(j)]==k
            assert all((i in top)==(l in top) for i,l in zip(B,pi))
            results[k]=tuple(diag)
    elements=set(results.values())
    assert len(elements)==len(results) and all(tuple((x+y)%pp for x,y in zip(a,b)) in elements
                                             for a in elements for b in elements)
    assert len(top)%len(elements)==0
    return results


def check_phases(M,W,B,p,top,H,b,D):
    """Two independent order computations and the regular-slice orbit test."""
    K=M.K
    reg=[i for i in top if order(M.lab[i][0])%p]
    assert reg and len({M.lab[i][0] for i in reg})==1 and M.tables[M.lab[reg[0]][0]] is H
    j=reg[0]
    top=[j]+[i for i in top if i!=j]
    G=phase_group(M,W,B,p,top)
    focal,fixed,eq=fusion_data(M,H,b,D,p)
    index=len(D)//len(focal)
    # The field Q(zeta_E) has E or 2E roots of unity, depending on parity.
    roots=set(K.roots)
    if M.E%2:
        roots.update(K.scale(-1,t) for t in K.roots)
    def star_test(i,k):
        return all(any(K.mul(t,W[row][i])==W[row][k] for t in roots) for row in B)
    # Test the root criterion for every regular top column. Compare the
    # anchor orbit with the independently computed diagonal symmetries.
    for i in reg:
        assert all(W[row][i]!=K.zero for row in B)
        orbit={k for k in reg if star_test(i,k)}
        assert len(orbit)==index
        if i==j:
            assert orbit==set(G).intersection(reg)
    assert len(G)==index*len(fixed)  # Test of the conjectural full order.
    return dict(phase_order=len(G),focal_order=len(focal),regular_phase_order=index,
                fusion_fixed=[cname(u) for u in fixed],
                fusion_classes=[sorted(cname(x) for x in eq[u]) for u in D if u==min(eq[u])],
                phase_anchor=j,phase_modulus=p**vp(M.E,p),
                phase_vectors=[dict(target=k,exponents=list(seq)) for k,seq in G.items()])


def further_checks(M,p,W,B,H,b,D,delta,info):
    K,n,E=M.K,M.n,M.E
    d=vp(len(D),p)
    top=[i for i in B if delta[i]==d]
    info.update(check_phases(M,W,B,p,top,H,b,D))
    mass=sum(Fraction(1,p**(2*delta[i])) for i in B)
    assert mass<=1
    is_flat=all(K.mul(W[i][j],K.bar(W[i][j]))==K.num((n//p**delta[i])**2)
                for i in B for j in top)
    assert is_flat==(mass==1)
    # Compare the numerical equality test with the local Brauer-pair definition.
    nil=nilpotent_test(M,H,b,D,p)
    assert nil==(mass==1)
    # The full height-zero p-twist multiset, from ordinary local counts.
    F=derived(D)
    Z=[x for x in D if all(conj(t,x)==x for t in D)]
    e=crt(E,p)
    def powers(indices):
        return Counter((M.tw[i]*e)%E for i in indices)
    expected=Counter()
    for u_name,_,k,kp in info["top_terms"]:
        u,=[t for t in Z if cname(t)==u_name]
        m=order_mod(u,F)
        assert k==kp and k%m==0
        expected.update({i*E//m:k//m for i in range(m)})
    assert expected==powers(top)
    top_exp=lcm(*(order_mod(u,F) for u in Z))
    assert top_exp==lcm(*(E//gcd(E,j) for j in expected))
    # Test all traces of T_p^k and W_p T_p^k in their original simple basis.
    # A permutation character is a nonnegative integer. These checks are
    # necessary consequences only, not a numerical test of a basis choice.
    tp=[]
    wp=[]
    for k in range(p**vp(E,p)):
        t=K.sum(K.z(M.tw[i]*e*k) for i in B)
        w=K.div(K.sum(K.mul(W[i][i],K.z(M.tw[i]*e*k)) for i in B),n)
        for x in (t,w):
            assert not any(x[1:]) and x[0]>=0
        tp.append(t[0])
        wp.append(w[0])
    assert all((E//gcd(E,e*M.tw[i]))<=p**delta[i] for i in B)
    if len(H.H)==len(D):
        r0=sum(1 for x in Z if x in F)
        if len(Z)==len(D):
            assert tp[1%len(tp)]==len(H.X)
        for k in range(1,p**vp(E,p)+1):
            tr=K.sum(K.scale(cnt,K.z(q*k)) for q,cnt in expected.items())
            assert tr==K.num((len(D)//len(F))*sum(power(x,k) in F for x in Z))
        assert len(top)==len(Z)*len(D)//len(F) and len(Z)%r0==0
    return dict(mass=str(mass),nilpotent=nil,top_twist_exponent=top_exp,
                top_twist_multiset=sorted(expected.items()),trace_T_powers=tp,trace_WT_powers=wp)


def morita_test(p):
    """Enumerate the two split products and their centers."""
    elements=list(product(range(p),repeat=5))
    def mult(x,y,dual):
        a,b,c,u,v=x
        i,j,k,r,s=y
        if dual:
            out=(a+i,b+j-u*i,c+k-v*i,u+r,v+s)
        else:
            out=(a+i+u*j+v*k,b+j,c+k,u+r,v+s)
        return tuple(t%p for t in out)
    centers=[sum(all(mult(x,y,d)==mult(y,x,d) for y in elements) for x in elements)
             for d in (False,True)]
    assert centers==[p,p*p]
    # Verify the dual pairing <k.f, k.x> = <f,x> for the two actions.
    V=list(product(range(p),repeat=3))
    for (a,b,c),(i,j,k),(u,v) in product(V,V,product(range(p),repeat=2)):
        assert (a*(i+u*j+v*k)+(b-u*a)*j+(c-v*a)*k-(a*i+b*j+c*k))%p==0
    return centers


def showcase(M,p,W):
    """Separate hard tests of hand calculations and two failed bounds."""
    K=M.K
    if M.name=="S3":
        matrices={
            2: [[3,3,0],[3,3,0],[0,0,6]],
            3: [[4,-2,2],[-2,4,2],[2,2,4]],
            5: [[6,0,0],[0,6,0],[0,0,6]]}
        assert [r[:3] for r in W[:3]]==[[K.num(x) for x in r] for r in matrices[p]]
        if p==3:
            assert [r[5:] for r in W[:3]]==[[K.num(2*x)]*3 for x in (1,1,-1)]
        if p==2:
            assert [r[3:5] for r in W[:3]]==[[K.num(3*x)]*2 for x in (1,-1,0)]
    if M.name=="D8":
        assert M.E==4 and M.lower(2)[0][0]==K.num(48)  # 48/64
    if M.name=="D16":
        i,j=M.names.index("1|rho1"),M.names.index("(12345678)|z0")
        assert W[i][j]==K.scale(2,K.add(K.z(1),K.z(-1)))
        assert K.mul(W[i][j],W[i][j])==K.num(8)
        value=Fraction(vp(8,2),2)-vp(16,2)
        assert value==Fraction(-5,2)<4-3-3
    if M.name=="D30" and p==3:
        # u=r^5, a=r^3. The block with a-characters +/-1 at the
        # regular flux meets two distinct centralizer blocks at u.
        r=generators("D30")[0]
        u,a=power(r,5),power(r,3)
        assert M.rep[u]==u and M.E==30
        L=M.tables[u]
        H=M.tables[M.G[0]]
        b,=[b for b in H.blocks(3) if "rho1" in b]
        assert set(b)=={"rho1","rho4","rho6"}
        eb=H.idem(b,3)
        over=[c for c in L.blocks(3) if L.acts(eb,c[0],3)]
        assert parts(over)==parts([["z"+str(k) for k in range(15) if k%5==j] for j in [1,4]])
        # Test the idempotent before reduction. The central sum for b
        # equals the two Fourier idempotents e_{+1}+e_{-1} of <a>.
        for x in H.H:
            lhs=K.sum(K.scale(H.deg[f],K.bar(H.X[f][x])) for f in b)
            rhs=K.zero
            for m in range(5):
                if power(a,m)==x:
                    rhs=K.scale(6,K.add(K.z(6*m),K.z(-6*m)))
            assert lhs==rhs
        for i,k in enumerate((6,1,4)):
            row=M.lab.index((M.G[0],"rho"+str(k)))
            for j in range(15):
                y=M.lab.index((u,"z"+str(j)))
                expected=K.zero
                if j%5 in (1,4):
                    expected=K.scale(10,K.z((-1 if j%5==1 else 1)*10*i))
                assert W[row][y]==expected
    if M.name=="C6":
        # The (0,j) corner pairs complex characters by congruence, not by negation.
        for i,j in product(range(6),repeat=2):
            assert W[i][j]==K.num(6//p if (i-j)%(6//p)==0 else 0)



def signed_example():
    """An explicit signed isometry of TWO principal local blocks only.

    The permutation is zero-based in the within-block order of blocks.json.
    Exhaustively check the certificate. No search heuristic is needed.
    """
    X,Y=Double("S4"),Double("2T")
    A,U=X.verify(2)
    B,V=Y.verify(2)
    a,b=A["blocks"][0],B["blocks"][0]
    f=[0,7,1,8,14,4,12,5,11,2,3,10,9,16,6,15,13,17]
    sign=[1,1,-1,-1,-1,-1,1,1,-1,-1,1,1,-1,1,1,1,1,1]
    x=a["indices"]
    y=[b["indices"][j] for j in f]
    assert X.E==Y.E==12 and X.n==Y.n==24 and sorted(f)==list(range(len(x))) and len(x)==len(y)
    assert [a["defect"],b["defect"]]==[3,3]
    assert [sum(order(z)==2 for z in L.tables[L.G[0]].defect_group(tuple(row["ordinary_block"]),2))
            for L,row in ((X,a),(Y,b))]==[5,1]
    for i,(v,w) in enumerate(zip(x,y)):
        assert X.tw[v]==Y.tw[w] and vp(X.dims[v],2)==vp(Y.dims[w],2)
        for j,(r,s) in enumerate(zip(x,y)):
            assert U[v][r]==X.K.scale(sign[i]*sign[j],V[w][s])
    assert Counter(U[i][j] for i in x for j in x)!=Counter(V[i][j] for i in y for j in y)
    assert sum(a["normalizer_heights"].values())==22 and sum(b["normalizer_heights"].values())==18
    assert sum(4**vp(Y.dims[i],2) for i in y if Y.lab[i][0]==Y.G[0])==16
    return dict(permutation=f,signs=sign,arrows=[[X.names[i],sign[k],Y.names[j]]
                                                for k,(i,j) in enumerate(zip(x,y))])


def run(dest=None):
    primes={"C6":(2,3),"S3":(2,3,5),"D8":(2,),"D16":(2,),"S4":(2,3),
            "A4":(2,3),"2T":(2,3),"A5":(2,3,5),"S5":(2,3,5),"D30":(2,3,5)}
    events=blocks=sectors=entries=positive=saturated=0
    out={}
    matrices={}
    print("group  p   rank    sizes of all blocks (size^multiplicity)")
    for name,ps in primes.items():
        M=Double(name)
        out[name]=dict(order=M.n,exponent=M.E,labels=M.names,dimensions=M.dims,
                       twist_powers=M.tw,cases=[])
        matrices[name]=dict(E=M.E,denominator=M.n,phi=M.K.mod,labels=M.names,S=M.S,W={})
        for p in ps:
            data,W=M.verify(p)
            showcase(M,p,W)
            for row in data["blocks"]:
                if row["defect"]:
                    positive+=1
                    saturated+=int(row["mass"]=="1")
            events+=1
            blocks+=len(data["blocks"])
            sectors+=data["sections"]
            entries+=M.r**2
            cnt=Counter(len(x["indices"]) for x in data["blocks"])
            fmt=" ".join(f"{s}^{m}" if m>1 else str(s) for s,m in sorted(cnt.items(),reverse=True))
            print(f"{name:5s}  {p}    {M.r:3}    {fmt}")
            out[name]["cases"].append(data)
            matrices[name]["W"][str(p)]=W
    cert=signed_example()
    centers={str(p):morita_test(p) for p in (2,3)}
    print("PASS  signed S4 / binary tetrahedral isometry on both 18-label blocks.")
    print(f"PASS  {events} group-prime cases, {blocks} blocks, {sectors} section maps, "
          f"{entries} local matrix entries.")
    print(f"PASS  {positive} blocks of positive defect, {saturated} attaining equality.")
    print("PASS  Diagonal symmetry groups, focal indices and mixed-entry root tests.")
    print("PASS  D30 split Brauer image and all 45 mixed entries of the three specified rows.")
    print("PASS  split products, center orders by p:",centers)
    if dest is not None:
        dest.mkdir(parents=True,exist_ok=True)
        (dest/"blocks.json").write_text(json.dumps(dict(doubles=out,centers=centers,signed_example=cert),
                                                    indent=2,ensure_ascii=False)+"\n")
        (dest/"matrices.json").write_text(json.dumps(matrices,separators=(",",":"))+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,help="also export blocks.json and matrices.json")
    run(parser.parse_args().output)
