"""Small signed static lists and ordinary pairs of four-columns at eight."""
from fractions import Fraction as Q
from itertools import combinations, product
from signedtwelve import square, values
from fourblocks import allowed


def candidates():
    for f in range(4,20):
        for g in range(f,400):
            if not (square(f*g) or square(2*f*g)):
                continue
            x = 1-Q(1,f)-Q(1,g)
            for a,b in product(values(f,f==g),values(g,f==g)):
                if (f==4 and a>0) or (g==4 and b>0):
                    continue
                if f==g and a!=b and (a%2 or b%2 or a>b):
                    continue
                u,v = Q(a,f),Q(b,g)
                z = 1-u-v
                if z<=0 or 2*(u*u+v*v)+z*z/3>1 or a*u+b*v+z*z/x>8:
                    continue
                yield f,g,a,b,x+z


def small_lists():
    odd = []
    high = []
    for f,g,a,b,L in candidates():
        if f<=15 and g<=255:
            assert L>=Q(7,8)
            if (f%2 or g%2) and L<1:
                odd.append((f,g,a,b))
        if 48*L*L>47:
            continue
        assert f!=g
        # A rational row with valuation one at an inert odd prime
        # has to pair with the other rational row.
        if any((f%p==0 and f%(p*p) or g%p==0 and g%(p*p))
               and ((f+g)%(p*p) or (a-b)%p) for p in (3,5)):
            continue
        high.append((f,g,a,b))
        assert f%8==0 or g%8==0
        if L<Q(15,16):
            assert (f,g,a,b)==(8,18,4,8)
    assert odd==[(5,10,1,6),(5,20,1,12)]
    return high


def repeated():
    keep = set()
    for blocks,x,y,slack in allowed():
        if blocks[2]!=blocks[3]:
            continue
        G = (x[0],x[1],y[1])
        for i,j in combinations(range(4,8),2):
            row = lambda r: (x[r],y[r],blocks[r])
            if row(i)!=row(j):
                continue
            c,d = sorted([r for r in range(4,8) if r not in (i,j)],key=row)
            assert row(c)!=row(d)
            assert blocks[2]==0
            if x[0]%2:
                assert x[c]%2 and x[d]%2 and blocks[c]==0 and blocks[d]==1
            else:
                assert x[i]%2
            keep.add((G,row(i),row(c),row(d)))
    return keep


def run():
    print("Signed lists at eight with 48 L^2 <= 47",small_lists())
    print("Ordinary four-columns with paired labels at eight")
    for case in sorted(repeated()):
        print(*case)


if __name__=="__main__":
    run()
