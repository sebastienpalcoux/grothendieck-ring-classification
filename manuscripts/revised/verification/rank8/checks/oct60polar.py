"""Two local Verlinde coefficients for mixed rows at conductor 60."""
from fractions import Fraction as F
from itertools import product


def orbit(k,l,a,b):
    rows = set()
    for _ in range(4):
        rows.add((k,l,a,b))
        rows.add((k,-l,-a,-b))
        a,b = -b,a
    return rows


def rows():
    # Coordinates are multiplied by eight. Normalize k>0 up to sign.
    for k,l,a,b in product((4,8),range(-16,17,2),
                            range(-16,17),range(-16,17)):
        if not (l or a or b):
            continue
        if (l+2*a)%4 or (l+2*b)%4:
            continue
        group = orbit(k,l,a,b)
        if max(group)!=(k,l,a,b):
            continue
        n = len(group)
        cost = n*k*k,n*l*l,n*(a*a+b*b)
        if max(cost)>256:
            continue
        terms = []
        values = set()
        for k,l,a,b in group:
            r,s = l+2*a,l+2*b
            d = k*k+r*r
            values.add(d&-d)
            terms.append((F(k*k*r*r,64*d), F(k*k*r*(r+s),64*d)))
        if len(values)==1:
            yield (*cost, cost[0] if l else 0), tuple(map(sum,zip(*terms)))


def integral(a):
    return a.denominator%2==1


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    data = tuple(rows())
    count = [0,0,0]
    def visit(left,first,x,y):
        if first>=0:
            count[0]+=1
            if integral(x/8):
                count[1]+=1
                if integral(y/16):
                    count[2]+=1
        for i in range(max(0,first),len(data)):
            cost,(t,u) = data[i]
            new = tuple(a-b for a,b in zip(left,cost))
            if min(new)>=0:
                visit(new,i,x+t,y+u)
    visit((512,256,256,256),-1,F(0),F(0))
    assert len(data)==18 and count==[2465,125,0]
    print('Conductor 60, mixed rows: 18 orbits, 2465 multisets, none integral.')


if __name__=='__main__':
    run()
