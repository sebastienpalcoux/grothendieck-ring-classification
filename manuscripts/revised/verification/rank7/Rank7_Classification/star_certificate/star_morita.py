"""Exact arithmetic for the five-vertex Morita construction. No input files.

Indices 0,1,2,3 represent F_2^2, added by xor. Vertex O is the centre.
Matrix rows in the representation of the based ring are inputs. In a
crossing matrix columns are incoming paths, rows are outgoing paths.
"""
from functools import lru_cache as cache
from itertools import product
from math import gcd

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

# The commutative Q-algebra s²=2, r²=2+2s, i²=-1, u²=2-4s.
# All calculations use only these four relations, including conjugation.
def times_s(x):
    return {k ^ 1: n * (2 if k & 1 else 1) for k,n in x.items()}

def monomial(j,k):
    m = j & k
    x = {j ^ k: (2 if m & 1 else 1) * (-1 if m & 4 else 1)}
    for bit, coeff in ((2,2),(8,-4)):
        if m & bit:
            y = times_s(x)
            x = {k: 2*x.get(k,0) + coeff*y.get(k,0) for k in x.keys() | y.keys()}
    return tuple(x.items())

table = [[monomial(j,k) for k in range(16)] for j in range(16)]

class K:
    __slots__ = ('n','d','h')
    def __init__(self,n,d=1):
        if isinstance(n,int):
            n = (n,)+(0,)*15
        assert d>0 and len(n)==16
        g = gcd(d,*n)
        if g != 1:
            n = tuple(t//g for t in n)
            d //= g
        self.n,self.d = tuple(n),d
        self.h = hash((self.n,d)) if d!=1 or any(n[1:]) else hash(n[0])
    def __hash__(self): return self.h
    def __eq__(self,x):
        if isinstance(x,int):
            return self.d==1 and self.n[0]==x and not any(self.n[1:])
        return isinstance(x,K) and self.n==x.n and self.d==x.d
    def __bool__(self): return any(self.n)
    @cache(16384)
    def __add__(self,y):
        if not y: return self
        if not self: return y
        if isinstance(y,int): y=K(y)
        if self.d==y.d:
            return K(tuple(u+v for u,v in zip(self.n,y.n)),self.d)
        return K(tuple(u*y.d+v*self.d for u,v in zip(self.n,y.n)),self.d*y.d)
    __radd__=__add__
    def __neg__(self): return K(tuple(-u for u in self.n),self.d)
    def __sub__(self,y): return self+(-y)
    def __rsub__(self,y): return (-self)+y
    @cache(32768)
    def __mul__(self,y):
        if not self or not y: return K(0)
        if isinstance(y,int): return K(tuple(y*v for v in self.n),self.d)
        x=[0]*16
        for j,a in enumerate(self.n):
            if a:
                for k,b0 in enumerate(y.n):
                    if b0:
                        for l,c0 in table[j][k]:
                            x[l]+=a*b0*c0
        return K(x,self.d*y.d)
    __rmul__=__mul__
    def __truediv__(self,n):
        assert isinstance(n,int) and n>0
        return K(self.n,self.d*n)
    def conjugate(self):
        return K(tuple(-v if 4<=j<12 else v for j,v in enumerate(self.n)),self.d)

one,s,r,I,u = (K(tuple(int(j==k) for j in range(16))) for k in (0,1,2,4,8))
d = 2+2*s
di = (s-1)/2
ri = r*di
z = (2-s+u)/2
bar = lambda t: t.conjugate()
assert d*di==r*ri==1 and z*bar(z)==1 and z+bar(z)==2-s
G = tuple(range(4))
O = 4
D = G+(O,)
f = (0,2,3,1,O)
F = (0,3,1,2,O)
a = (one,I,-I,one)
b = (-di,s*(-1+I)/4,s*(-1-I)/4,one/2)
c = (one,s*(1+I)/2,s*(1-I)/2,z)

def chi(j,k):
    return (-1)**((j & k).bit_count())

def edges(x,y):
    if x==O==y: return G
    if x==O or y==O: return (0,)
    return ()

def ue(x,y):
    if x==O==y: return D
    if O in (x,y) or y==F[x]: return (0,)
    return ()

def crossing(x,y,t,w,i,l,j,k):
    """Regular C from x--i-->y--l-->t to x--j-->w--k-->t."""
    if x!=O:
        if t!=O: return chi(x,t)
        return int(k==l^x)
    if t!=O: return a[j]*chi(j^t,i)/2
    if w!=O:
        if y!=O: return chi(w,y)*di
        return bar(a[l])*int(i==l^w)*ri
    if y!=O: return chi(j^y,k)*ri/2
    return chi(j,k)*bar(a[l]*b[l^j])*int(i==l^k)

@cache(None)
def leg(x,y,t,w,i,l,j,k,second=False):
    if second:
        x,y,t,w,l,j = F[x],F[y],F[t],F[w],f[l],f[j]
    value = crossing(x,y,t,w,i,l,j,k)
    if y==O==t: value *= c[l]
    if x==O==w: value *= bar(c[j])
    return value

def inclusion(x,y,i):
    """Isometry of U into VW. Output is middle vertex, V and W indices, weight."""
    if x!=O and y!=O:
        assert y==F[x]
        return [(O,0,0,one)]
    if y!=O: return [(O,f[y],0,one)]
    if x!=O: return [(O,0,k,one*chi(x,f[k])/2) for k in G]
    if i==O: return [(t,0,0,one/2) for t in G]
    return [(O,i,k,one*chi(i,f[k])/2) for k in G]

@cache(None)
def block(x,y,t,w,i,l,j,k):
    """Compress the product crossing to U."""
    return sum(v*q*leg(h,y,t,m,j1,l,n,l1,True)*leg(x,h,m,w,i1,n,j,k1)
               for h,i1,j1,v in inclusion(x,y,i)
               for m,k1,l1,q in inclusion(w,t,k)
               for n in edges(h,m))

def incoming(e,x,t):
    return [(y,i,l) for y in D for i in e(x,y) for l in edges(y,t)]

def outgoing(e,x,t):
    return [(w,j,k) for w in D for j in edges(x,w) for k in e(w,t)]

def check_crossings():
    h=(0,3,2,1,O)
    sigma=(0,1,3,2,O)
    for e,C in ((edges,leg),(ue,block)):
        total=0
        for x,t in product(D,repeat=2):
            L,R=incoming(e,x,t),outgoing(e,x,t)
            assert len(L)==len(R)
            M=[]
            for y,i,l in L:
                column=[]
                for w,j,k in R:
                    v=C(x,y,t,w,i,l,j,k)
                    if e==ue:
                        assert bar(v)==C(h[t],h[w],h[x],h[y],sigma[k],sigma[j],sigma[l],sigma[i])
                    column.append(v)
                for a0 in M:
                    assert sum(v*bar(u0) for v,u0 in zip(column,a0))==0
                assert sum(v*bar(v) for v in column)==1
                M.append(column)
                total+=1
        print(C.__name__,total,'unitary columns')

def check_reflection():
    """Test the tensor reversal before compression, and its restriction to U."""
    alpha, beta, lam = (0,3,2,1,O), (0,1,3,2,O), (0,2,1,3,O)
    def P(x,y,i,j):
        return chi(lam[i],j)*one/2 if x==y==O else one
    for i,j in product(G,repeat=2):
        assert lam[i]==F[alpha[i]]==f[beta[i]]
        assert P(O,O,i,j)==P(O,O,j,i)
        assert sum(P(O,O,i,k)*P(O,O,k,j) for k in G)==int(i==j)
    for second in (False,True):
        count=0
        for x,t in product(D,repeat=2):
            for (y,i,l),(w,j,k) in product(incoming(edges,x,t),outgoing(edges,x,t)):
                left=sum(P(w,t,k,m)*leg(alpha[t],alpha[w],alpha[x],alpha[y],
                       m,beta[j],beta[l],i,not second) for m in edges(w,t))
                right=sum(P(x,y,h,i)*bar(leg(x,y,t,w,h,l,j,k,second))
                          for h in edges(x,y))
                assert left==right
                count+=1
        assert count==544
    for x,t in product(D,repeat=2):
        for i in ue(x,t):
            rev={}
            for y,j,k,z0 in inclusion(x,t,i):
                for u0,v0 in product(edges(t,y),edges(y,x)):
                    accumulate(rev,(alpha[y],u0,v0),z0*P(t,y,k,u0)*P(y,x,j,v0))
            assert clean(rev)=={(h,j,k):v0 for h,j,k,v0 in
                                inclusion(alpha[t],alpha[x],beta[i])}
    print('Reflection on V and W, 544 entries each, and all columns of I')

def arrows(e,x):
    return [(y,i) for y in D for i in e(x,y)]

def loops(e,x):
    return [((y,i),(t,j),(x,k)) for y,i in arrows(e,x)
            for t,j in arrows(e,y) for k in e(t,x)]

def accumulate(out,w,value):
    if value: out[w]=out.get(w,0)+value

def clean(M):
    return {k:v for k,v in M.items() if v}

def move(e,C,x,y,l,p):
    """Move an edge of H over the three factors of a vector at x."""
    state={((x,0),)+w+((y,l),):q for w,q in p.items()}
    for step in (3,2,1):
        out={}
        for path,value in state.items():
            a0=path[step-1][0]
            b0,i=path[step]
            t,k=path[step+1]
            for h,j,v in outgoing(e,a0,t):
                loc=C(a0,b0,t,h,i,k,j,v)
                if loc:
                    new=path[:step]+((h,j),(t,v))+path[step+2:]
                    accumulate(out,new,value*loc)
        state=clean(out)
    return {path[1:]:val for path,val in state.items()}

def check_constants():
    def transform(v):
        return [sum(t*chi(h,j) for j,t in enumerate(v))/2 for h in G]
    assert transform(a)==list(map(bar,a)) and transform(b)==list(map(bar,b))
    for h in G:
        assert a[h]*b[h]==bar(b[h])
        assert b[h]*bar(b[h])==one/4-di*int(h==0)
        assert sum(b[t]*bar(b[t^h]) for t in G)==int(h==0)-di
        assert sum(bar(b[t]*b[t^h]) for t in G)==a[h]/2-di
        for k in G:
            assert a[h]*a[k]==a[h^k]*chi(h,k)
            assert sum(b[t]*bar(b[t^h]*b[t^k]) for t in G)==chi(h,k)*bar(b[h]*b[k])-di/2

def j_column(x,y,i):
    """The path coefficients of J. An index of -1 indicates the unit."""
    if x!=O:
        return {((O,0),(y,0)):one} if i<0 else {((O,0),(y,x)):a[x]}
    if y!=O:
        return {((O,j),(y,0)):a[j]/2 for j in G}
    col={}
    for k in (G if i<0 else [i]):
        col[((k,0),(O,0))]=di if i<0 else ri*bar(a[k])
        for j in G:
            col[((O,j),(O,k))]=chi(j,k)*(ri/2 if i<0 else bar(a[k]*b[k^j]))
    return col

def cross_at(C,x,vec,t):
    """Apply a crossing at positions t,t+1 of the path."""
    out={}
    for w,coeff in vec.items():
        start=x if t==0 else w[t-1][0]
        (y,i),(z0,l)=w[t:t+2]
        for h,j,k in outgoing(edges,start,z0):
            v0=C(start,y,z0,h,i,l,j,k)
            if v0:
                accumulate(out,w[:t]+((h,j),(z0,k))+w[t+2:],coeff*v0)
    return clean(out)

def check_j():
    n=0
    for x,y in product(D,repeat=2):
        ind=((-1,) if x==y else ())+tuple(edges(x,y))
        for i in ind:
            col=j_column(x,y,i)
            for other in ind:
                col2=j_column(x,y,other)
                assert sum(bar(t)*col2.get(w,0) for w,t in col.items())==int(i==other)
            for t,l in arrows(edges,y):
                v0={w+((t,l),):u for w,u in col.items()}
                v1=cross_at(crossing,x,cross_at(crossing,x,v0,1),0)
                if i<0:
                    rhs={((t,l),)+w:u for w,u in j_column(t,t,-1).items()}
                else:
                    rhs={}
                    for h,j,k in outgoing(edges,x,t):
                        scale=crossing(x,y,t,h,i,l,j,k)
                        for w,u in j_column(h,t,k).items():
                            accumulate(rhs,((h,j),)+w,scale*u)
                assert v1==clean(rhs)
                n+=1
    print(n,'equations of the near-group isometry J')

def shift(x,g): return O if x==O else x^g

def left(x,y,i,g):
    if x==y==O:return i^g,one
    return i,one if x!=O else K(chi(g,y))

def right(x,y,i,g):
    if x==y==O:return i,K(chi(g,i))
    return i,one if x==O else K(chi(g,x))

def check_translations():
    def phase(x,y,i,g):return chi(g,i) if x==y==O else 1
    num=0
    for x,t,g in product(D,D,G):
        for (y,i,l),(w,j,k) in product(incoming(edges,x,t),outgoing(edges,x,t)):
            u,q=left(x,y,i,g)
            v0,p0=left(w,t,k,g)
            assert q*crossing(x,y,t,w,u,l,j,v0)==p0*phase(x,w,j,g)*crossing(
                shift(x,g),y,t,shift(w,g),i,l,j,k)
            u,q=right(x,y,i,g)
            v0,p0=right(w,t,k,g)
            assert q*crossing(x,y,t,w,u,l,j,v0)==p0*phase(y,t,l,g)*crossing(
                x,shift(y,g),shift(t,g),w,i,l,j,k)
            num+=2
    print(num,'entries for left and right contractions')

def check_projection():
    for x,t in product(D,repeat=2):
        cols=[{(h,i,k):q for h,i,k,q in inclusion(x,t,j)} for j in ue(x,t)]
        for source in incoming(edges,x,t):
            y,i,k=source
            avg={}
            for g in G:
                for m in edges(shift(y,g),t):
                    loop,q=left(F[y],F[t],m,F[g])
                    if loop==k:
                        u,p0=right(x,shift(y,g),i,g)
                        accumulate(avg,(shift(y,g),u,m),p0*bar(q)/4)
            proj={}
            for col in cols:
                if source in col:
                    for w,t0 in col.items():
                        accumulate(proj,w,t0*bar(col[source]))
            assert clean(avg)==clean(proj)
    print('The four middle translations average to I I*')


def check_triangular_source():
    """The trivalent of H transported from leaf 0 by the regular action."""
    ell=(s+z,one,one,one)
    op={}
    for q in G:
        state={((0,0),(O,0),(O,q),(0,0),(O,0)):ell[q]}
        for step in (3,2,1):
            out={}
            for path,val in state.items():
                x=path[step-1][0]
                w,j=path[step]
                t,k=path[step+1]
                for y,i,l in incoming(edges,x,t):
                    loc=bar(leg(x,y,t,w,i,l,j,k))
                    if loc:
                        new=path[:step]+((y,i),(t,l))+path[step+2:]
                        accumulate(out,new,loc*val)
            state=clean(out)
        for path,val in state.items(): accumulate(op,path[2:],val)
    src=clean(op)
    assert len(src)==48
    for w in loops(edges,O):
        value=src.get(w,0)
        w2=tuple((f[y],F[i]) for y,i in w)
        assert value==src.get(w2,0)
        if w[0][0]==O: assert value==src.get(w[1:]+w[:1],0)
        (y,i),(t,j),(_,k)=w
        if y!=O: assert value==chi(k,y)*ell[k]*di
        elif t!=O: assert value==chi(i,t)*ell[i]*di
        elif i^j^k: assert value==0
        else:
            val=a[j]*a[k]*sum(ell[q]*c[q]*b[j^q]*chi(k,q) for q in G)
            assert value==val*ri*bar(c[i]*c[j]*c[k])
    trivalent={g:{((O,0),(O,i),(g,0)):ell[i]*chi(g,i) for i in G} for g in G}
    trivalent[O]=src
    cups=[]
    for second in (False,True):
        def C(*args):return leg(*args,second)
        cup={g:{((O,0),(g,0)):one} for g in G}
        cup[O]={((g,0),(O,0)):di for g in G}
        for i in G:
            l=F[i] if second else i
            cup[O][((O,l),(O,l))]=ri*a[i]*bar(c[i]*c[i])
        cups.append(cup)
        for tensor,deg in ((cup,2),(trivalent,3)):
            for x in D:
                for t,j in arrows(edges,x):
                    vec={((t,j),)+w:q for w,q in tensor[t].items()}
                    for m in range(deg):
                        vec=cross_at(C,x,vec,m)
                    assert vec=={w+((t,j),):q for w,q in tensor[x].items()}
    assert cups[0][0]==cups[1][0] and cups[0][O]!=cups[1][O]
    print('Different H cups and common trivalent, %d nonzero entries at the centre'%len(src))

delta=1+s
p0=r*(-1-I*(3-s))/4
v=(r*(1-I*(3-s))/4,r*(1+I*delta)/4,
   r*(delta-I)/4,r*(delta-I)/4,(-1+I*delta)/2)
p=dict(zip(loops(ue,0),(p0,one,one)+v,strict=True))
assert len(p)==8

def slide(x,g,w):
    result=()
    for y,i in w:
        j=i^g if x==O==y and i!=O else i
        g=F[g]
        result+=((y^g if y!=O else O,j),)
        x=y
    return result

def central_source():
    q=move(ue,block,0,O,0,p)
    assert all(w[0]==(O,0) for w in q)
    q={w[1:]:t for w,t in q.items()}
    assert len(q)==169
    for g in G:
        assert {slide(O,g,w):t for w,t in q.items()}==q
    return q

def full_transport(q):
    source={x:{slide(0,x,w):t for w,t in p.items()} for x in G}
    source[O]=q
    for x in D:
        for y,l in arrows(edges,x):
            result=move(ue,block,x,y,l,source[x])
            target={((y,l),)+w:t for w,t in source[y].items()}
            assert result==target,(x,y,l)
    print('U trivalent, all 12 transport equations')

def formula():
    e=-3*s+2*I
    a1=2+s
    a2=a1*(1+2*I)
    a3=a1-I*d
    a4=-4-3*s+I*d
    b1=-2*r*(1+I*s)
    b2=r*s*(1-I)
    b3=2*I*r
    b4=-2*s*(1+I)
    tbl=(
        (e,a2,-s,-s,b1),
        (a2,a1,a3,-s,b2),
        (-s,-s,a1,a4,b3),
        (-s,a3,a2,a1,b2),
        (b1,b2,b2,b3,b4),
    )
    tr=r*(4*s-2+2*I*(1-s))
    out={}
    def put(w,t):
        for i in range(3):
            assert out.setdefault(w,t)==t
            if w[0][0]!=O: break
            w=w[1:]+w[:1]
    for g in G:
        for w,t in p.items():
            path=slide(0,g,w)
            for j in range(3):
                if path[j][0]==O:
                    s0=path[j+1:]+path[:j+1]
                    assert out.setdefault(s0,t*di)==t*di
        for j,k in product(D,repeat=2):
            put(slide(O,g,((O,0),(O,j),(O,k))),tbl[j][k]*di/4)
    out[((O,O),)*3]=tr*di/4
    return out

def slices(q):
    """Independently check all slice products and their middle blocks."""
    phi=[a[i]*bar(c[i]) for i in G]+[one]
    h=[c[i]*bar(c[f[i]]) for i in G]+[one]
    kappa=[bar(phi[f[i]]) for i in D]
    def B(i,j):
        if O in (i,j): return 2*di if i==j else ri
        return bar(b[i^j])
    def small(y):
        return [(O,j) for j in edges(O,y)]+[(0,j) for j in edges(0,y)]
    def middle(y,w,ix):
        g=y if y!=O else f[w]
        def u(t):
            return v[O] if t==O else v[t^g]*phi[f[t]]*bar(phi[t])
        if w!=O and y!=O:
            x=sum(B(O,t)*u(t) for t in D)
            assert x==h[y]
            return x
        if w!=O:
            phase=chi(ix,g)*bar(c[ix]) if ix!=O else a[F[w]]
            return phase*sum(B(ix,t)*u(t) for t in D)
        phase=chi(g,F[ix])*c[f[ix]]*ri if ix!=O else bar(a[g])*di
        return phase*sum(bar(B(f[ix],f[t]))*u(t) for t in D)
    count=0
    for y in D:
        for w,j in arrows(ue,y):
            L={(i,u):block(0,x,y,O,0,t,0,i) for i in ue(O,y)
                                          for u in small(y) for x,t in (u,)}
            R={(u,k):block(t,0,O,w,0,0,b0,k) for k in ue(w,O)
                                           for u in small(w) for t,b0 in (u,)}
            P={}
            for m,n in product(small(y),small(w)):
                x,a0=m
                t,b0=n
                P[m,n]=sum(p[((x,0),(t,e),(0,0))]*block(x,t,w,y,e,b0,a0,j)
                           for e in ue(x,t))
            for i,k in product(ue(O,y),ue(w,O)):
                value=sum(L[i,m]*P[m,n]*R[n,k] for m,n in P)
                assert value==q[((y,i),(w,j),(O,k))]
                count+=1
            if y!=O or w!=O:
                if y!=O: assert list(L.values())==[phi[F[y]]*c[f[y]]]
                if w!=O: assert list(R.values())==[di*bar(phi[w]*c[f[w]])]
                for m,n in P:
                    ix=small(w).index(n) if y!=O else small(y).index(m)
                    assert middle(y,w,ix)==P[m,n]
                continue
            K0=small(O)
            for i,k in product(D,repeat=2):
                assert L[i,K0[k]]==h[i]*B(f[i],f[k])*kappa[k]
                assert R[K0[i],k]==(one if i==O else ri)*phi[i]*bar(B(i,k))*h[k]
                if i==k==O: val=p0*L[j,K0[O]]
                elif i==O: val=L[j,K0[k]]
                elif k==O: val=R[K0[i],j]
                elif j==O:
                    val=phi[i]*kappa[k]*ri*sum(chi(i^F[k],m)*v[m] for m in G)/2
                else:
                    t=sum(v[m^j]*bar(b[i^m])*b[f[k^m]]*bar(phi[m]*kappa[m]) for m in G)
                    val=chi(i,j)*c[f[k]]*chi(F[j],k)*bar(c[i])*(t+ri*v[O]/2)
                assert val==P[K0[i],K0[k]],(i,k,j)
    assert q==formula()
    assert count==169
    print('All',count,'entries of the central slices verified')


def check_fourier(q):
    """Check the 32 coefficients retained in the shortened calculation."""
    P=[[chi(x,y)*one/2 if O not in (x,y) else int(x==y) for y in D] for x in D]
    table={
        '000':3-s+I*(3+s),
        '004':r*(s-1+I*(1-2*s)),
        '012':1+I,'023':1+I,'031':delta*(-3+I),
        '111':1-I*(3+2*s),'333':1-I*(3+2*s),'222':delta+I*(5+3*s),
        '132':-delta*(1+I),'044':-2*s*(1+I),
        '124':-r*(1+I*delta),'234':-r*(1+I*delta),'143':r*(-delta+I),
        '444':r*(2*s-1+I*(1-s))}
    keep={tuple(map(int,t[i:]+t[:i])):x for t,x in table.items() for i in G[:3]}
    assert len(keep)==32
    norm=0
    for a0,b0,k in product(D,repeat=3):
        if (a0%4)^F[b0%4]^f[k%4]: continue
        amp=sum(P[a0][i]*P[b0][j]*P[k][l]*q[((O,i),(O,j),(O,l))]
                for i,j,l in product(D,repeat=3))
        assert 2*d*amp==keep[a0,b0,k]
        norm+=amp*bar(amp)
    mixed=sum(t*bar(t) for w,t in q.items() if w[0][0]!=O or w[1][0]!=O)
    assert norm==7+5*s/4 and mixed==3*s-1
    assert norm+mixed==sum(t*bar(t) for t in p.values())==6+17*s/4
    print('32 Fourier coefficients and both squared norms')

if __name__=='__main__':
    check_constants()
    check_j()
    check_translations()
    check_projection()
    check_crossings()
    check_reflection()
    check_triangular_source()
    Q=central_source()
    slices(Q)
    check_fourier(Q)
    full_transport(Q)
