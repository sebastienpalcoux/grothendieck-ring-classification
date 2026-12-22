"""Rational supporting inequalities for a single long quadratic pair."""
from math import gcd, isqrt, lcm
from fractions import Fraction as F
from quarticbounded import Pair, axis, R
from functools import cache

# Sparse affine forms. The constant has key -1.
class Lin(dict):
    def __add__(a,b):
        r=Lin(a)
        for k,x in vec(b).items():
            z=r.get(k,0)+x
            if not z:r.pop(k,None)
            else:r[k]=z
        return r
    __radd__=__add__
    def __mul__(a,b):
        if not b:return Lin()
        assert type(b) in (int,F)
        return Lin((k,x*b) for k,x in a.items())
    __rmul__=__mul__
    def __truediv__(a,b):return a*F(1,b)
    def __neg__(a):return a*(-1)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b

def vec(a):
    if isinstance(a,Lin):return a
    assert type(a) in (int,F)
    return Lin({-1:a}) if a else Lin()

class Model:
    def __init__(self):
        self.rows=[]
        self.forms=[]
        self.count=0
    def var(self):
        a=Lin({self.count:1})
        self.count+=1
        return a
    def new(self,n):
        return [self.var() for _ in range(n)]
    def ge(self,a,b=0):self.rows.append(vec(a-b))
    def bound(self,a,l,h):
        self.ge(a,l);self.ge(h,a)
    def eq(self,a,b=0):
        self.ge(a,b);self.ge(b,a)
    def psd(self,H,terms=()):
        # Schur block with columns c over positive scalars l.
        n=len(H)
        rows=[list(h)+[c[i] for c,l in terms] for i,h in enumerate(H)]
        for j,(v,w) in enumerate(terms):
            rows.append(list(v)+[w if k==j else 0 for k in range(len(terms))])
        A=[[vec(v) for v in row] for row in rows]
        for i,row in enumerate(A):
            assert len(row)==len(A)
            for j in range(i):assert row[j]==A[j][i]
            self.ge(row[i])
        self.forms.append(A)
    def norm(self,c,v):
        self.psd([[c]],[([x],w) for x,w in v])
    def cut(self,t):
        if len(t)==1:
            j,=t
            assert 0<=j<len(self.rows)
            return self.rows[j]
        j,*v=t
        assert 0<=j<len(self.forms)
        A=self.forms[j]
        assert len(v)==len(A)
        r=Lin()
        for i,u in enumerate(v):
            if not u:continue
            for k in range(i+1):
                if v[k] and A[i][k]:
                    r+=A[i][k]*(u*v[k]*(1 if k==i else 2))
        return r
    def verify(self,cert):
        # Nonnegative integer combination strictly negative on [-4,4]^n.
        r=Lin()
        for m,*v in cert:
            assert all(type(c)==int for c in (m,*v)) and m>0
            r+=self.cut(v)*m
        a=r.pop(-1,0)
        return a+4*sum(abs(x) for x in r.values())<0

def mat(M,*z):
    return [[v+sum(a*T[i][k] for a,T in z) for k,v in enumerate(r)] for i,r in enumerate(M)]

def times(a,M):
    return [[a*v for v in row] for row in M]

@cache
def rad(n):
    B=10**12
    return F(isqrt(B*B//n),B)

class Cone(Model):
    def __init__(self,row,moving=False):
        super().__init__()
        d,g,p,a,ns,G,l,h,L,H,cap=row
        self.data=row
        k=axis(d,g)
        self.axes=(d,g,k)
        t,Q,x,Y2,Y1,Y3,J,w,u,p0,r,z,tw=self.new(13)
        s=J+w+u
        self.s,self.t,self.Q=s,t,Q
        P={d:2*J-s,g:2*(p0+w)-s,k:2*(p0+u)-s}
        self.P=P
        q={d:2*x-t,g:0,k:0}
        if moving:
            q[g],q[k]=self.new(2)
            self.bound(q[g]+q[k],-2*x,0)
        self.q=q
        y={d:Y2-Q,g:Y1,k:Y3}
        self.bound(t,l,h);self.bound(Q,L,H);self.ge(cap,t+Q)
        self.ge(Q,1-2*t);self.ge(Q,2*t-1)
        if moving:
            self.bound(x,0,F(1,10**12) if moving==1 else F(2,10**9));self.bound(p0,0,x)
        else:
            self.bound(x,0,F(2,10**9));self.bound(p0,0,x/2)
        self.ge(J,F(1,50));self.ge(w);self.ge(u)
        self.bound(s,F(6,25),1)
        slack=F(1,10**8) if moving==1 else F(26,10**5)
        self.bound(Y2,-slack,slack)
        self.bound(Y1+Y3,-slack,slack)
        self.bound(r,0,F(1,10**5));self.bound(z,-F(9,1000),F(9,1000))
        af=1-a-t
        bf=1-Q-sum(F(i.c,i.m) for i in G)
        self.ge(af);self.ge(af,2*r)
        weights=([(Q+Y1,2*(t+q[g])),(Q-Y1,2*(t-q[g]))] if moving
                 else [(Q,t),(Y1,t)])
        self.norm(8-sum(F(i.cost,R) for i in G),weights+[(z,r),(bf-z,af-r)])
        B=self.new(len(G))
        self.B=B
        self.wf=wf=1-s-sum(B)
        self.af,self.bf=af,bf
        self.ge(wf,tw);self.ge(wf,-tw)
        for v,b in zip(B,G):
            self.ge(v,rad(b.p.n)*F(b.l,b.m) if isinstance(b.p,Pair) else F(b.l,b.m))
        # The difference on the short pair, measured in units of 1/sqrt(g).
        if isinstance(p,Pair):
            self.BT=BT=4*self.var()
            self.ge(B[0]+BT*rad(p.g));self.ge(B[0]-BT*rad(p.g))
        self.cols={}
        for m in self.axes:
            cf=[(q[m],y[m],P[m],1)]
            if isinstance(p,Pair) and p.g==m:
                cf.append((-F(m*p.Y,p.n*p.m),F(G[0].y,p.m),BT,F(m,2)))
            if g==m:cf.append((2*r-af,2*z-bf,tw,F(1,2)))
            self.cols[m]=cf
            for j,L0 in enumerate([4,4,2]):
                self.norm(F(gcd(m,L0),m),[(b[j],b[3]) for b in cf])
            lam=2 if m==5 else 1
            for sig in [1,-1]:
                S=[(a+sig*b,c,e) for a,b,c,e in cf]
                if m==5 and sig==-1:
                    # The separate estimates already imply this bound.
                    continue
                self.psd([[F(4,m),0],[0,F(2,lam*m)]],
                         [([v,c],e) for v,c,e in S]+[([P[m],0],F(1,2*lam))])
                for j in (1,-1):
                    self.norm(F(2,m)-j*rad(m)*S[0][0],[(P[m],F(1,lam))])

        sz=[1]+[i.l for i in G]+[2]
        n=len(sz)
        D=[[int(i==j)*z for j in range(n)] for i,z in enumerate(sz)]
        def moment(v,values):
            T=[[0]*n for _ in range(n)]
            for i,j in enumerate([v]+[2*x for x in values]):
                T[0][i]=T[i][0]=j
            for i in range(1,n-1):
                for j in range(i,n-1):T[i][j]=T[j][i]=self.var()
                T[i][-1]=T[-1][i]=sz[i]-T[i][0]-sum(T[i])
            T[-1][-1]=2-T[-1][0]-sum(T[-1])
            return T
        A=moment(t,[F(b.a,b.m) for b in G]+[af])
        V=moment(Q,[F(b.c,b.m) for b in G]+[bf])
        self.D,self.A,self.V=D,A,V
        self.psd(mat(D,(-1,A)));self.psd(mat(D,(-1,V)))
        self.psd(mat(D,(1,V),(-2,A)))
        self.psd(mat(times(2,D),(-3,A),(1,V)))
        self.M=[2]+sz[1:]
        self.psd(mat(D,(1,V),(2,A),(-F(1,2),[[a*b for b in self.M]for a in self.M])))
        self.c=[s]+[2*b for b in B]+[2*wf]
        self.cross([])
        if len(G)==2:
            for i,b in enumerate(G,1):
                if b.m%2:
                    for j in range(n):self.eq(A[i][j],V[i][j])

    def block(self,weights):
        for a,b in zip(self.A,self.V):
            self.eq(sum((x-y)*w for x,y,w in zip(a,b,weights)))
    def cross(self,groups):
        D,A,V=self.D,self.A,self.V
        co=[x-2*y for x,y in zip(self.M,self.c)]
        terms=[(self.c,1)]
        k=4
        for r,values in groups:
            terms.append((values,r))
            k-=r
            co=[u-v for u,v in zip(co,values)]
        if k:terms.append((co,k))
        else:
            for b in co:self.eq(b)
        for x,u,v,c in [(1,1,0,2),(1,0,1,2),(1,1,1,3),(1,-1,1,1),(2,3,1,6)]:
            self.psd(mat(times(x,D),(u,A),(v,V)),[(a,F(b,c))for a,b in terms])
        X=times(2,D);Y=times(2,A);Z=mat(D,(1,V))
        self.psd([a+b for a,b in zip(X+Y,Y+Z)],[(a+a,F(b,2)) for a,b in terms])
    def ordinary(self,ps=(),rs=(),trans=False,*,isolated=None):
        # ps each (conductor, lower bound on V/(4+V)).
        s,t,Q=self.s,self.t,self.Q
        if trans:
            assert not (ps or rs)
            o=self.new(4)
            self.ge(o[0])
            for v in o[1:]:self.ge(v,o[0])
        else:
            assert len(ps)*2+len(rs)==4
            o=self.new(len(ps)+len(rs))
            for v in o:self.ge(v)
            for i,r in enumerate(rs,len(ps)):
                if isinstance(r,tuple):self.bound(o[i],*r)
                elif r:self.eq(o[i],F(1,r))
                # An isolated length may precede smaller lengths. Omit the
                # comparison there and retain the row numbers of later cuts.
                if i>len(ps):
                    if isolated is not None and rs[i-len(ps)-1]==isolated:self.ge(0)
                    else:self.ge(o[i-1],o[i])
            T=[(s,1)]+[(v,F(1,2) if i<len(ps) else F(1,4)) for i,v in enumerate(o)]
            self.norm((1+t)/2,T)
            self.norm((1+t+Q)/3,T)
            self.norm(1,T+[(1-t,(3+Q-4*t)/2)])
        self.eq(s+sum(o),1)
        for i,m in enumerate(self.axes,1):
            vecs=[(self.P[m],1)]
            if trans:vecs.append((2*(o[0]+o[i])-sum(o),1))
            else:
                for j,(a,b) in enumerate(ps):
                    if m==a:vecs.append((o[j],F(1,2)/b))
            if len(vecs)==1:continue
            self.norm(F(gcd(m,2),m),vecs)
            lam=2 if m==5 else 1
            for sig in ([1] if lam==2 else [1,-1]):
                S=[(a+sig*b,e) for a,b,c,e in self.cols[m]]
                self.norm(F(4,m),S+[(v,F(h,2*lam))for v,h in vecs])
                for j in (1,-1):
                    self.norm(F(2,m)-j*rad(m)*S[0][0],[(v,F(h,lam)) for v,h in vecs])
        return o
