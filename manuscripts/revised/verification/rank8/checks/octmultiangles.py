"""Exact dual inequalities for the two four-element orbits at q=64."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod
from pathlib import Path
import json

D = (1,12,8,24,5,60,40,120)
# q Y_8, q v, q X_8, q r, M_60
profiles = ((-32,48,-24,-12,128),(-32,48,-24,-4,128),
            (-32,48,-24,4,64),(-32,48,-8,-12,128),
            (-32,48,-8,-4,128),(-32,48,8,-12,128),
            (-16,48,-8,-12,128),(0,64,-24,-12,64),
            (0,64,8,-28,128))
scale = 10**16
den = 10**13


def root(x):
    return Q(isqrt(int(x*scale**2)),scale)


def energy(x):
    return 7-30*x-12*root(x*(1-6*x))


def eta(b,g):
    return (-1)**bin(b & g).count("1")


def linear(*terms):
    r = {}
    for coeff,v in terms:
        for i,c in v.items():
            r[i] = r.get(i,0)+coeff*c
    return {i:c for i,c in r.items() if c}


def encode(v):
    return {i:int(scale*c) for i,c in v.items() if c}


def levels(b,k):
    y,v,x,r,h = profiles[k]
    if b == 4:
        t = (128+2*v)//4
        for mass,c in ((Q(t+2*r,192),1),(Q(t-r,96),Q(-1,2)),(Q(64-t,64),0)):
            if mass:
                yield mass, [(c,-1 if c==0 else 1)]
    elif b in (2,6):
        if b==6:
            x=y=0
        n = 32 if b==2 else 64
        for s in (1,-1):
            if n+s*x:
                yield Q(n+s*x,128), [(s,0)]
            if 64-n+s*y:
                yield Q(64-n+s*y,128), [(0,s)]
    else:
        a = Q(1,2) if b in (1,7) else (1 if b==3 else Q(128+h,256))
        yield a, [(1,0),(-1,0)]
        if a!=1:
            yield 1-a, [(0,1),(0,-1)]


def rays(b,k):
    d = D[b]
    c3 = [(1,1),(Q(-1,3),1),(0,Q(-1,2))]
    if d%3==0:
        c3 = [(1,0),(-1,0),(0,Q(3,2)),(0,Q(-3,2))]
    c5 = (1,-1) if d%5==0 else (1,Q(-1,5))
    for mass,pairs in levels(b,k):
        rows = set()
        for (x,y),(j,l),a,w in product(pairs,c3,c5,(1,Q(-1,7))):
            u = a*w
            p = j*x*u
            z = l*x*u*(-1 if b in (2,4) else 1)
            q = y*j*u*(-1 if b==4 else 2*eta(b,5))
            h = y if b==4 else (1 if x else -1)
            if b in (3,5,6):
                rows.add((p,q,z,1,h,0,0,0,0,0))
            else:
                rows.add((p,q,z,1,h,j,l,a,x,y))
        yield mass, sorted(rows)


class Model:
    def variable(self,key):
        return {self.names.setdefault(key,len(self.names)):1}

    def mode(self,b):
        k,sign,r = self.profile,self.sign,self.trial
        contact = (sign[0]==4)+2*(sign[1]==4)
        inds,V = [],[]
        for weight,rows in rays(b,k):
            z = []
            for ray in rows:
                z.append(len(self.names))
                self.variable(('w',len(self.weights)))
                self.weights.append(z[-1])
                V.append(ray)
            self.equal.append(linear((-weight,self.one),(1,dict.fromkeys(z,1))))
            inds.extend(z)

        def moment(*cols,level=0):
            return {i:prod(w[t] for t in cols) for i,w in zip(inds,V)
                    if (not level or level==w[4]) and all(w[t] for t in cols)}

        self.values[b] = [moment(i) for i in range(3)]
        if b in (3,5,6):
            return
        a = self.active[b] = [self.variable(('a',b,s)) for s in range(2)]

        def gram(cols,add,H,level=0):
            mat = [[moment(i,j,level=level) for j in cols] for i in cols]
            for j,row in enumerate(mat):
                row.extend(t[j] for t in add)
            mat.extend(row+bottom for row,bottom in zip(add,H))
            self.grams.append(mat)

        if b in (2,7):
            self.equal.append(moment(4,7))
            if not contact:
                self.equal.extend([moment(4,5),moment(4,6)])
            if b==7:
                self.equal.append(moment(8))
            self.equal.append(linear((1,a[0]),(1,a[1]),(-2,moment(0))))
            n = {} if b==2 and r>=5 else self.variable(('n',b))
            for level in (1,-1):
                cols,row = [3],[{}]
                if level==1:
                    cols.append(0)
                    row.append(linear((Q(1,2),a[0]),(Q(-1,2),a[1])))
                    if r in (1,2) or r>=5:
                        cols.append(8)
                        x = profiles[k][2]
                        dx = x-32*(1 if x>0 else -1)*(1 if r!=2 else -1)
                        row.append({0:Q(dx,64)} if b==2 else {})
                elif r>=9 and b==2:
                    cols.append(9)
                    row.append({})
                for j in (5,7):
                    no_E = b==2 and j==5 and r==11
                    if j==5 and contact==3 and not no_E:
                        continue
                    z = self.variable(('h',b,j))
                    q = (1 if contact==1 else -1) if j==5 and contact else 0
                    cols.append(j)
                    row.append(z if level==1 or no_E else linear((q,moment(4,j)),(-1,z)))
                gram(cols,[row],[[linear((Q(1,2),self.one),(Q(level,4),n))]],level)
        else:
            cols = [3,0,7]
            rows = [[{},linear((root(Q(1,2)),p)),{}] for p in a]
            if b==1:
                def aux(j,w):
                    cols.append(j)
                    for i,x in enumerate(w):
                        rows[i].append(self.variable(('z',j,i)) if x is None
                                       else {0:x*root(Q(1,2))})
                if contact in (1,2) and r!=4:
                    aux(4,[0 if t==1 else None for t in sign])
                if r in (5,6,7,8):
                    aux(4,((1,None),(-1,None),(None,1),(None,-1))[r-5])
                if r>=9:
                    self.equal.append(moment(9))
                    aux(8,(0,0))
                    aux(9,(Q(1,2),Q(1 if r==9 else -1,2)))
                    aux(4,(0,0))
            if contact!=3:
                cols.append(5)
                for i in range(2):
                    rows[i].append(self.variable(('j',b,i)) if contact&(1<<i) else {})
            gram(cols,rows,[[self.one,{}],[{},self.one]])

    def __init__(self,k,sign,r):
        self.names,self.weights = {},[]
        self.equal,self.positive,self.grams = [],[],[]
        self.profile,self.sign,self.trial = k,tuple(sign),r
        self.one = self.variable('1')
        self.values,self.active = {},{}
        for b in range(1,8):
            self.mode(b)
        assert len(self.names)<=640

        def scalar(b,g):
            return root(Q(1,D[b]))*eta(b,g)

        def value(g,j):
            return linear((Q(1,8),self.one),
                          *((scalar(b,g)/8,self.values[b][j]) for b in range(1,8)))
        self.p = [value(g,0) for g in range(8)]
        self.y = [value(g,1) for g in range(8)]
        self.z0 = value(0,2)
        self.equal.extend((self.p[0],self.y[0]))
        for t,m in enumerate(sign):
            for g in range(4):
                v = eta(abs(m),g)*(1 if m>0 else -1)
                self.positive.append(linear(*((v*scalar(b,g),a[t])
                                                for b,a in self.active.items())))
        if r==3:
            self.positive.append(linear((Q(83,100),self.one),(1,self.values[2][1])))
        if r==4:
            self.positive.append(linear((root(Q(1,6)),self.one),(1,self.values[1][0])))

    def arrays(self,l,h):
        slope = (energy(h)-energy(l))/(h-l)
        G = [[{} for i in range(8)] for j in range(8)]
        for i in range(7):
            G[i][i] = self.p[i+1]
            G[7][i] = G[i][7] = self.y[i+1]
        G[7][7] = linear((energy(l)-l*slope+Q(1,10**9),self.one),(slope,self.z0))
        A = [linear((-l,self.one),(1,self.z0)),linear((h,self.one),(-1,self.z0))]
        return ([encode(v) for v in A+self.positive],
                [encode(v) for v in self.equal if v],
                [[[encode(v) for v in row] for row in M] for M in self.grams+[G]])

    def verify(self,l,h,multipliers):
        A,R,M = self.arrays(l,h)
        w,z,squares = multipliers
        assert (len(w),len(z),len(squares))==(len(A),len(R),len(M))
        assert all(isinstance(t,int) and t>=0 for t in w)
        assert all(isinstance(t,int) for t in z)
        total = [0]*len(self.names)
        error = 0

        def add(c,v):
            nonlocal error
            error += abs(c)
            for i,t in v.items():
                total[i] += c*t

        for t,v in zip(w+z,A+R):
            add(den*t,v)
        for L,N in zip(squares,M):
            for a in L:
                assert len(a)==len(N) and all(isinstance(t,int) for t in a)
                for i,row in enumerate(N):
                    for j,v in enumerate(row):
                        add(a[i]*a[j],v)
        take = set(self.weights)
        top = total[0]+sum(max(0,t) if i in take else 2*abs(t)
                           for i,t in enumerate(total) if i)
        assert top*10**10+error*scale<0,(self.profile,self.sign,self.trial,l,h)


def tasks():
    for k in range(9):
        if k<3:
            for s in ((1,1),(2,-2),(7,-7)):
                yield k,s,0
        for s in ((1,4),(4,1)):
            if k>=6:
                yield k,s,4
            for r in ((1,2) if k==4 else (0,)):
                yield k,s,r
        if k not in (4,5):
            yield k,(4,4),0
        else:
            for r in (3,5,6,7,8,9,11 if k==4 else 10):
                yield k,(4,4),r


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    data = json.loads(Path(__file__).with_suffix('.txt').read_text())
    assert len(data)==len(list(tasks()))
    n = 0
    for (k,s,r),proof in zip(tasks(),data):
        assert proof[:3]==[k,list(s),r]
        a = Model(k,s,r)
        l = Q(95,1000)
        for endpoint,m in proof[3:]:
            h = Q(endpoint)
            assert l<h<=Q(1,7)
            a.verify(l,h,m)
            n += 1
            l = h
        assert l==Q(1,7)
    assert len(data)==56 and n==111
    print("Conductor 120, valuation 15/2. The 111 dual certificates for 56 cases leave one projected tuple.")


if __name__=='__main__':
    run()
