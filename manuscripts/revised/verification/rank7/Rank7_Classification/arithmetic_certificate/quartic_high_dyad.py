"""Two local tests in the quartic case, using only Python integers."""
from itertools import product


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def vm(x,A):
    return tuple(dot(x,y) for y in zip(*A))


basis = tuple(tuple(int(i==j) for i in range(4)) for j in range(4))


def poly(k):
    # Lower coefficients, image of x under a generator (two signs at k=24).
    p,g = {
        15: ((1,4,-4,-1),(-2,0,1,0)),
        16: ((2,0,-4,0),(0,-3,0,1)),
        20: ((5,0,-5,0),(0,-3,0,1)),
        24: ((1,0,-4,0),(0,-4,0,1))
    }[k]
    power = list(basis)
    for i in range(3):
        power.append(vm([-n for n in p],power[i:i+4]))
    T = tuple(tuple(power[i+j] for i in range(4)) for j in range(4))

    def mul(x,y):
        return vm(x,[vm(y,M) for M in T])

    square = mul(g,g)
    A = basis[0],g,square,mul(square,g)
    if k==24:
        B = tuple(tuple((-1)**i*z for z in basis[i]) for i in range(4))
    else:
        B = tuple(vm(v,A) for v in A)
    return T,A,B


def tensor():
    # 1, phi, sqrt(2), phi*sqrt(2)
    def t(i,j):
        a,b = i%2+j%2,i//2+j//2
        m,n = ((1,0),(0,1),(1,1))[a]
        return ((m,n,0,0),(0,0,m,n),(2*m,2*n,0,0))[b]
    T = tuple(tuple(t(i,j) for i in range(4)) for j in range(4))
    A = basis[0],(1,-1,0,0),basis[2],(0,0,1,-1)
    B = basis[0],basis[1],(0,0,-1,0),(0,0,0,-1)
    return T,A,B


def anisotropic(k):
    T,A,B = tensor() if k==40 else poly(k)
    aut = A,B,tuple(vm(v,B) for v in A)
    assert len({*aut,basis})==4
    for M in aut:
        for i,j in product(range(4),repeat=2):
            assert vm(T[i][j],M)==vm(M[i],[vm(M[j],t) for t in T])
    small = list(product(range(4),repeat=4))
    # Subtract a rational integer from x to clear its first coordinate.
    orbits = [(x,[vm(x,M) for M in aut])
              for y in product(range(8),repeat=3) for x in [(0,)+y]]
    count = [0,0]
    for c in (0,1):
        for v in product(range(8),repeat=3):
            G = (4>>c,)+v
            if not any(t%2 for t in G):
                continue
            H = [[dot(w,G) for w in row] for row in T]
            for x in small:
                y = vm(x,H)
                if dot(x,y)%8==0 and any(t%2 for t in y):
                    break
            else:
                count[0] += 1
                F = tuple(t<<c for t in G)
                for x,others in orbits:
                    u = dot(x,F)%8
                    if u%4!=2 or any(dot(y,F)%8!=u for y in others):
                        continue
                    if (dot(x,vm(x,H))<<c)%8==4:
                        count[1] += 1
                        break
    return tuple(count)


# In conductor 20 use the basis 1,phi,t,t*phi.
def pair(x,y):
    a,b = x
    c,d = y
    return a*c+b*d,a*d+b*c+b*d


def mul(x,y):
    u,v,r,s = x[:2],x[2:],y[:2],y[2:]
    def add(x,y):
        return x[0]+y[0],x[1]+y[1]
    return add(pair(u,r),pair((2,1),pair(v,s)))+add(pair(u,s),pair(v,r))


def sigma(x):
    a,b,c,d = x
    return a+b,-b,-c-2*d,c+d


def trace(x):
    return 4*x[0]+2*x[1]


def conjugate_product(z):
    a = sigma(z)
    b = sigma(a)
    return mul(a,mul(b,sigma(b)))


def valuation():
    lifts = [0, 0]
    for j in (0, 1):
        for z in product(range(2), repeat=4):
            a = mul(z,z)
            if j:
                a = mul((2,0,-1,0),a)
            # O/2 has residue field F_4 and square-zero radical.
            if tuple(x%2 for x in mul(a,a)) != (1,0,0,0):
                continue
            lifts[j] += 1
            if j:
                assert trace(a)%8 == 4
            else:
                assert a[0]%2 and tuple(x%4 for x in a[1:]) in ((0,0,0),(2,0,2))
    count = 0
    for s in (-1, 1):
        for r in product(range(2), repeat=4):
            a = tuple(x+4*y for x,y in zip((s,2,0,2),r))
            delta = tuple((x-y)//2 for x,y in zip(sigma(a),a))
            assert trace(a)%8 == 0 and all((x-y)%2==0 for x,y in zip(sigma(a),a))
            b = conjugate_product(a)
            n = mul(a,b)[0]
            assert (trace(mul(mul(delta,delta),b))*pow(n,-1,16)+trace(a))%16 == 8
            count += 1
    return lifts,count


def shape():
    out = 0
    for x in product(range(4),repeat=4):
        x2 = mul(x,x)
        if any(v%2 for v in x2):   # x reduces to zero at the prime
            continue
        if trace(x)%8!=4 or trace(x2)%16!=8 or trace(mul(x2,x2))%32:
            continue
        out += 1
        assert x[0]%2==0 and x[1]==2 and x[2]==0 and x[3]%2==0
    return out


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("The arithmetic certificate uses Python assertions")
    counts = [anisotropic(k) for k in (15,16,20,24,40)]
    print("Anisotropic",counts)
    assert counts==[(64,0),(32,0),(64,0),(160,0),(112,0)]
    v,h = valuation(),shape()
    print("Conductor 20",v,h)
    assert v==([4,4],32) and h==4
