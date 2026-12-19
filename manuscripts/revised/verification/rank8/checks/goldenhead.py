"""Four static positions in Q(sqrt(5)), with a length at least 10^6."""
from collections import Counter
from fractions import Fraction as Q

from golden import choices, data, LIMITS, pairs, root
from threefixed import static_data

K = 10**6
L = Q(1, 400)+Q(1, K)
P = Q(2, K*K)/(Q(1, 10)-L)


def split_fail(w, a, t, e, s, loss):
    """The dyadic block on a moving pair with nontrivial W-residue.
    root rounds sqrt(1/5) up by at most 10^-14.
    """
    return abs(abs(t-w-2*s)-abs(e+a)*root(Q(1, 5))) > 2*loss+Q(1, 10**12)


def first_two(K=K, L=L, P=P):
    assert 5-Q(14, 5)-4*L-root(8*L) > root(Q(9, 5))+8*(P+Q(1, 500))+2*root(8*(P+Q(1, 500)))
    for z in pairs(500):
        w, a, _ = data(z)
        if w < Q(1, 10):
            continue
        s = Q(11, 20)-L-w
        assert s > 0
        if 5*s*s+a*a > 1+Q(20, K*K):
            continue
        for t, e, r, _ in choices(z):
            if r > 8 or t*t > 1 or abs(4*a+e) > 3:
                continue
            base = 5-4*w-t-root((9-(4*a+e)**2)/5)-8*P
            l = L+Q(1, 400)
            assert base-4*l-root((8-r)*(l+4*P)) > min(Q(3, 2), 1+root((1-t*t)/2))
            gap = base-4*L-root((8-r)*(L+4*P))
            for f in range(4, 400):
                bound = min(Q(3, 2), Q(4, f)+min(root(Q(8, f)), root(Q(1, 2))))
                if gap > 2*bound:
                    break
                for g in range(max(5, f), 400):
                    if gap > bound+Q(4, g)+root(Q(8, g)):
                        break
                    s = 1-w-Q(1, f)-Q(1, g)
                    if 5*(s-L)**2+a*a > 1+Q(20, K*K):
                        break
                    for b, j in static_data((f, g)):
                        u, v = b/f, j/g
                        if Q(4, f)+u+Q(4, g)+v < gap:
                            continue
                        q = 1-u-v-t
                        R = 8-r-b*u-j*v
                        if R < 0 or q*q > s*R or max(0, abs(q)-root(L*R))**2+t*t+2*u*u+2*v*v > 1:
                            continue
                        if any(abs(i*s+q) > root((C*C-(i*a+e)**2)/5)+i*(L+2*P)+root(R*(L+4*P))
                               for i, C in LIMITS):
                            continue
                        yield z, t, e, f, g, b, j, s, q


def dispose(K=K, L=L, P=P, third=400):
    count = Counter()
    for z, t, e, f, g, b, j, s, q in first_two(K, L, P):
        m, a = z
        if not a % 2 and m % 3:
            assert split_fail(*data(z)[:2], t, e, s, L+P+root(8*P))
            count[0] += 1
        elif 5 in (f, g) and ((a % 3 == 0 or a % 7 == 0 or a % 5 == 0) and m % 2 or f == 4 and b):
            count[1] += 1
        elif f != g and abs(sum((v-1)/h for v, h in ((b, f), (j, g)) if h % 4 == 2)) > root(8*L)+L:
            count[2] += 1
        elif z == (1, 3):
            assert 4*s+q > root(Q(4, 5))+4*(L+2*P)+root(8*(L+4*P))
            count[3] += 1
        else:
            assert z == (3, 5) and (f, g) == (4, 7)
            count[4] += 1
    print(f"  third length at least {third}, records and successive removals", sum(count.values()),
          [count[i] for i in range(5)])


def static_filter(f, b, K=K):
    if f[0] == 4 and 5 in f and b[0]:
        return False
    if f.count(6) == 2:
        return False
    if len(set(f)) == 3 and abs(sum((u-1)/v for v, u in zip(f, b) if v % 4 == 2)) > root(Q(8, K))+Q(1, K):
        return False
    return True


def large(K=K, N=4000):
    # 4 x + q <= 3 sqrt(2/5) + 8/N + 12/K + sqrt(M (4/N+5/K))
    p, v = Q(1, N), Q(1, K)
    B = 3*root(Q(2, 5))+8*p+12*v
    cap = B+root(8*(4*p+5*v))
    assert cap > Q(19, 10)
    end = (cap-1+root(Q(3, 2)))/4

    def rec(f=(), x=Q(1)):
        if len(f) == 3:
            for b in static_data(f):
                U = 2*sum((r/g)**2 for g, r in zip(f, b))
                M = 8-sum(r*r/g for g, r in zip(f, b))
                if U > 1 or M < 0:
                    continue
                q = 1-sum(r/g for g, r in zip(f, b))
                if 4*x+q > max(Q(19, 10), B+root(M*(4*p+5*v))):
                    continue
                if (max(0, abs(q)-root(M*v)))**2 > 2*(1-U) or q*q > x*M:
                    continue
                assert not static_filter(f, b, K), (f, b)
                yield f, b, 4*x+q
            return
        for g in range(f[-1] if f else 4, 400):
            if x-Q(3-len(f), g) > end:
                break
            if (g == 4 and f) or (g == 5 and f.count(5) == 2) or (g % 25 == 0 and 5 in f):
                continue
            yield from rec(f+(g,), x-Q(1, g))
    return list(rec())


def run():
    print("Golden field, four rational formal codegrees, largest at least 10^6")
    dispose()
    v = large()
    print("  preliminary records at H >= 4000", len(v))


if __name__ == "__main__":
    run()
