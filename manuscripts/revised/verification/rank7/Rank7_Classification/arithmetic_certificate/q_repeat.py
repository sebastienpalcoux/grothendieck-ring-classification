"""A quartet of equal static codegrees. All integers are bounded before
the integral projection calculation. The last height is proved in the text.
"""
from itertools import combinations_with_replacement as cwr
from q_static import (Counter,F,pf,mass,starts,unit,normclass,trace,divisors,
                      fundamental,sf,square,lcm,gcd,product,isqrt,bounds,inverse_bound)

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def sixes(f):
    for t, w in product(range(-isqrt(f),isqrt(f)+1), repeat=2):
        if 3+3*t*t+w*w != f or t*w > 0 or (t>=0 and w>=0):
            continue
        if t == 0 and 3%w:
            continue
        h = gcd(3*t,w)
        yield t,w,3*(f-3)//(h*h)


def preliminary():
    for g in range(6,14):
        for f in range(4,500):
            fs = (g,)*4+(f,)
            L = lcm(f,g)
            A = L - 4*(L//g) - L//f
            if 5*A*A > L*L + 20 or (g == 6 and not list(sixes(f))):
                continue
            s = F(A,L)
            for c in range(5,217):
                if c*A*A > L*L+4*c:
                    break
                if not fundamental(c):
                    continue
                for j in (0,1):
                    h = starts(c,fs,j)
                    if not h:
                        continue
                    m = min(t[0] for t in h)
                    p = inverse_bound(c,fs,m)
                    a,b = bounds(c,fs,s,s,p,3 if g==6 else 7)
                    if a>b:
                        continue
                    if g%2 and f!=g:
                        vals = (1,) if f%2 else range(-isqrt(7*f),isqrt(7*f)+1)
                        if not any((f+t)%2==0 and a <= 1-F(4,g)-F(t,f) <= b
                                   for t in vals):
                            continue
                    r = sf(c*(normclass(c) if j else 1))
                    if g==6:
                        z = set()
                        for t,w,B in sixes(f):
                            for x,y in product((1,-1),repeat=2):
                                Q = F(1,3) - F(1+t*x+w*y,f)
                                if a<=Q<=b:
                                    z.add(B)
                    else:
                        z = divisors(L*A)
                    for B in z:
                        if B*L%A or L*A%B:
                            continue
                        D = B*L//A
                        if sf(D)!=r or f*g**4 % D:
                            continue
                        yield g,f,c,j,B


def projected(g,f,N):
    """Nonunit columns (v_i, singleton entry, repeated trace, A*H_i).
    At f=g all five rows enter the trace and there is no singleton.
    """
    L = lcm(f,g)
    A = L - 4*(L//g) - L//f
    den = L*A*N*f
    def form(x,y):
        a,w,_,p = x
        b,z,_,q = y
        return g*(p*q*N*f+a*b*L*A*f+w*z*L*A*N)

    k = int(g!=f)
    t = 5-k
    cols = []
    for a in range(isqrt(N)+1):
        for w in range(-k*isqrt(f-1),k*isqrt(f-1)+1):
            for y in range(-isqrt(t*(g-t)),isqrt(t*(g-t))+1):
                p = -(L//f)*w-(L//g)*y
                if not a and (p%A or p<A):
                    continue
                x = (a,w,y,p)
                if form(x,x)%den==0 and form(x,x)<=g*den:
                    cols.append(x)

    def visit(start,rows,n2,w2,y2,wy,wn,yn):
        left = 6-len(rows)
        if not left:
            if any((n2,w2,y2,wy,wn,yn)) or gcd(*(x[0] for x in rows))!=1:
                return
            if any(all((p-z*a)%A==0 for a,w,y,p in rows) for z in range(A)):
                yield tuple(zip(*rows))
            return
        for i in range(start,len(cols)):
            x = cols[i]
            a,w,y,p = x
            if a*a*left > n2:
                break
            if w*w>w2 or y*y>y2 or any(form(x,z)%den for z in rows):
                continue
            if ((wy+w*y)**2>(w2-w*w)*(y2-y*y)
                or (wn+w*a)**2>(w2-w*w)*(n2-a*a)
                or (yn+y*a)**2>(y2-y*y)*(n2-a*a)):
                continue
            yield from visit(i,rows+(x,),n2-a*a,w2-w*w,y2-y*y,wy+w*y,wn+w*a,yn+y*a)

    yield from visit(0,(),N,k*(f-1),t*(g-t),k*t,0,0)



def seven(u,w,p):
    """The Q-root count and equality of the two dimensions on dual pairs."""
    for z in product((0,-1,1),repeat=6):
        pairs = Counter((j,a,b) for i,j,a,b in zip(z,u,w,p) if not i)
        if any(i%2 for i in pairs.values()):
            continue
        q = sum(x*y for x,y in zip(z,w))
        h = sum(x*y for x,y in zip(z,u))
        if any(140*i != 7*q*(5*a-b)+4*h*j for i,j,a,b in zip(z,u,w,p)):
            continue
        if any(not j and b==5 and i!=1 for i,j,b in zip(z,u,p)):
            continue
        if all((2*b+28*j)%5==0 for j,b in zip(u,p)):
            yield z


def verify():
    rows = set(preliminary())
    expected = {(6,6,24,0,1),(6,6,60,1,1),(7,4,8,1,35),(7,8,8,0,119),
                (8,8,8,0,3),(8,8,8,0,12),(10,4,5,0,7),(10,4,5,0,28)}
    expected.update((8,4,c,1,B) for B in (1,4,16) for c in (5,13,17))
    expected.update((8,4,c,int(c==24),B) for B in (2,8) for c in (8,24))
    assert rows == expected, rows^expected
    print('Arithmetic',len(rows))
    counts = Counter()
    final = []
    for g,f,B in sorted({(g,f,B) for g,f,c,j,B in rows if g>=7}):
        for u,w,t,p in projected(g,f,B):
            counts[g,f] += 1
            if g==7:
                assert min(a for a in u if a) <= 2
                if f==4:
                    assert sum(a==0 and z==5 for a,z in zip(u,p))<=1
                    final.extend((u,w,p,z) for z in seven(u,w,p))
            elif f==8:
                assert B==12 and u==(1,1,1,1,2,2)
                if all((2*a+8*b)%3==0 for a,b in zip(p,u)):
                    assert p==(2,2,-1,-1,1,-2)
            else:
                assert g==8 and f==4 and u.count(0)==1 and p[0]==2
                if abs(w[0])==1:
                    tr = 2 + w[0] + t[0]
                    if tr>=0:
                        assert tr==1 and len(set(zip(u[1:],p[1:])))>=4
    assert counts == {(7,4):6,(7,8):6,(8,4):10,(8,8):2}
    print('Projection',counts)
    assert final and all((u,w,p)==((1,1,2,2,3,4),(0,0,1,1,0,-1),
                                  (-4,-4,-3,-3,8,-1)) and z[:4]==(0,)*4
                         for u,w,p,z in final)
    print('Sevens',final)


if __name__=='__main__':
    verify()

