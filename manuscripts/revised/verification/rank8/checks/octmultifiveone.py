"""A common angular bound for the three modes unramified at five."""
from fractions import Fraction as Q
from octmultithreeone import root, modes


def cost(d, a, b, c):
    if d % 3 == 0:
        return max(abs(a), 2*abs(b), Q(3,2)*abs(c))
    ans = []
    for j,k in ((1,1), (Q(-1,3),1), (0,Q(-1,2))):
        u = j*a + (1 if d == 40 else -1)*k*c
        v = j*b
        if d == 5:
            ans.extend([abs(u-v), abs(u/2+v), abs(v)])
        else:
            ans.extend([abs(u), 2*abs(v)])
    return max(ans)


def lower(idx, x, y, t, weights=()):
    total = x+y+t+sum(2*h-h*h for h in weights)
    for d,m in modes:
        s = [1-2*(bin(g&m).count('1')%2) for g in range(1,8)]
        a = x-sum(u*u*v for u,v in zip(weights,s))
        b = y+2*sum(u*v for u,v in zip(weights,s))
        loss = Q(7,15) if idx == d else Q(1)
        total -= loss*cost(d,a,b,t)/root(d)[0]
    return total/8


def verify():
    if not __debug__:
        raise SystemExit("Assertions are required")
    lo = Q(1203,10000)
    t = Q(87,10)
    r = [Q(k,100) for k in (55,78,78,94,94,143,143)]
    for idx in (8,12,24):
        assert lower(idx,Q(15,7),Q(6,7),Q(1)) > lo+Q(1,10**5)
        z = lower(idx,Q(23),Q(127,10),t,r)
        for u in (lo,Q(1,7)):
            assert z > 7-30*u-12*root(u*(1-6*u))[0]+t*u+Q(1,50)


def run():
    verify()
    print("Conductor 120. Six bounds exclude valuation one at five.")


if __name__ == "__main__":
    run()
