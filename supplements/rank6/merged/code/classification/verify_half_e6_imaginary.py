"""Exact Gram and indicator obstruction for the nonselfdual half-E6 extension."""
from itertools import combinations_with_replacement, product
from math import isqrt

# Coordinates in the basis 1, sqrt(2), sqrt(3), sqrt(6).
def multiply(x, y):
    a,b,c,d=x
    A,B,C,E=y
    return (a*A+2*b*B+3*c*C+6*d*E, a*B+b*A+3*(c*E+d*C),
            a*C+c*A+2*(b*E+d*B), a*E+d*A+b*C+c*B)


def norm(x):
    a,b,c,d=x
    return (a*a+2*b*b-3*c*c-6*d*d)**2-2*(2*a*b-6*c*d)**2


def trace_pairs():
    zero=(0,0,0,0)
    # c[j] = 4*cos(pi*j/12).
    c=[(4,0,0,0),(0,1,0,1)]
    for j in range(2,25):
        v=multiply(c[-1],c[1])
        assert all(t%2==0 for t in v)
        c.append(tuple(t//2-u for t,u in zip(v,c[-2])))
    assert c[24]==c[0]
    return {(c[e],c[(2*e)%24]) for e in range(24)} | {(zero,c[e]) for e in range(1,24,2)} | {(zero,zero)}


def casimir():
    # Basis 1, g, rho, t, gt, rho*t. t^2=g+(1+g+2rho)*t.
    base=[[[1,0,0],[0,1,0],[0,0,1]],[[0,1,0],[1,0,0],[0,0,1]],[[0,0,1],[0,0,1],[1,1,2]]]
    def entry(i,j,k):
        z=base[i%3][j%3]
        deg=i//3+j//3
        if deg<2: return z[k%3] if k//3==deg else 0
        c=[0,1,0] if k<3 else [1,1,2]
        return sum(z[l]*c[m]*base[l][m][k%3] for l,m in product(range(3),repeat=2))
    return [[sum(entry(l,i,k)*entry(l,j,k) for l,k in product(range(6),repeat=2))
             for j in range(6)] for i in range(6)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def check():
    g=casimir()
    j=[[21,-3,-3,-2,-2,1],[-3,21,-3,-2,-2,1],[-3,-3,12,1,1,-2],
       [-2,-2,1,19,-5,-5],[-2,-2,1,-5,19,-5],[1,1,-2,-5,-5,4]]
    assert all(dot(g[a],j[b])==96*(a==b) for a,b in product(range(6),repeat=2))
    p=(6,0,-2,-1)  # 48/D
    dims=[(2,0,0,0),(2,0,0,0),(2,0,2,0),(4,2,2,2),(4,2,2,2),(10,8,6,4)]
    assert multiply(p,(144,96,80,56))==(48,0,0,0)
    allowed_q={(12,0,-4*t,-2*s*t) for s,t in product((1,-1),repeat=2)} | {(24,0,0,0)}
    trace=trace_pairs()
    assert len(trace)==20
    pairs=list(combinations_with_replacement(range(6),2))
    columns=0
    vectors=0
    minima=[None]*len(RAYS)
    for x in product(range(2),*(range(1+isqrt(g[a][a])) for a in range(1,6))):
        if not any(x) or sum(w*dot(r,x) for r,w in zip(j,x))>96: continue
        q=multiply(p,tuple(dot(x,v) for v in zip(*dims))) # 96*q_Z
        assert norm(q)
        if 96**4 % norm(q) or x[0] and q not in allowed_q: continue
        vectors+=1
        gram=[384*x[a]*x[b] for a,b in pairs]
        for t1,t2 in ([((4,0,0,0),(4,0,0,0))] if x[0] else trace):
            column=gram.copy()
            for t in (t1,t2):
                z=multiply(q,t)
                for w in x: column.extend(w*f for f in z)
            for i,ray in enumerate(RAYS):
                v=dot(column,ray)
                minima[i]=v if minima[i] is None else min(minima[i],v)
                assert v>=0
            columns+=1
    assert (vectors,columns)==(248,4713)
    hit=[]
    for e,f,h in product((1,-1),repeat=3):
        target=[384*g[a][b] for a,b in pairs]
        for vec in ((1,0,0,0,0,0),(1,e,f,0,0,h)):
            for w in vec: target.extend((384*w,0,0,0))
        hit.append(min(dot(target,r) for r in RAYS))
    assert max(hit)<0
    print(vectors,'restriction vectors,',columns,'columns,',len(RAYS),'separating functionals')
    print('Minimum on columns:',minima)
    print('Minimum on targets:',hit)


RAYS = [
    [
        -18578, -26042, 26042, 8681, 8681, 5208, 1448, -617, 2480,
        2480, 913, 350, -142, -142, -16, 232, 462, -219,
        232, -219, 67, -104167, -10000000, -625000, -1250000, 15720, -6734,
        -12649, 42068, -387, 1045, 3530, -5761, 3259, -1636, 778,
        1691, 3259, -1636, 778, 1691, -1211, 414, -568, -450,
        -104167, -10000000, -95538, 549260, -52083, -77017, -97839, -127900, -2189,
        -774, 2489, -4469, 3465, -666, 1972, 1695, 3465, -666,
        1972, 1695, -1259, 264, -1459, -499,
    ],
    [
        -1794480, -2604167, 2604167, 868056, 868056, 520833, 140136, -26979, 260417,
        260417, 93006, 32062, 3328, 3328, -15719, 12535, 25069, -17068,
        12535, -17068, 8039, -10416667, -1000000000, -62500000, -125000000, 1790114, -583627,
        -1081019, 3987006, -24376, 204684, 42812, -499636, 172467, -39476, 140973,
        266919, 172467, -39476, 140973, 266919, -60347, -38848, -61747, -104412,
        -10416667, -1000000000, -8831792, 56528518, -5208333, -8184970, -10197488, -13496826, -331989,
        -140368, 187780, -229584, 55470, 102164, 48263, 195457, 55470, 102164,
        48263, 195457, 56650, -75755, -48263, -76494,
    ],
    [
        -2603, -2604, 2604, 584, 584, 521, 535, -623, 114,
        114, -2, 652, 6, 6, -11, 32, 62, -22,
        32, -22, 9, -10417, -1000000, -62500, -125000, 73, 598,
        -5229, 9411, 5208, -313, 7812, -3906, 333, -592, 138,
        -174, 333, -592, 138, -174, -133, 231, -156, 307,
        -10417, -1000000, -34233, 67086, -5208, -2287, -9456, -863, 5208,
        768, 7777, 2462, 476, -528, 262, -514, 476, -528,
        262, -514, -257, 174, -386, 136,
    ],
    [
        114, -260, 260, -62, -62, 52, 21, 9, 15,
        15, 4, 10, 2, 2, -4, 1, 2, -1,
        1, -1, 1, -1042, -100000, -6250, -12196, 521, 390,
        593, 934, 36, 33, 83, 66, 18, -14, 33,
        -6, 18, -14, 33, -6, -5, -3, -22, -16,
        -1042, -100000, 2572, 12500, 521, 279, 655, 810, -78,
        -19, 43, -76, 0, 12, 0, 15, 0, 12,
        0, 15, 12, -8, 0, -1,
    ],
]


if __name__=="__main__": check()
