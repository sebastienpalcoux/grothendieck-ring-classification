"""The primitive mass three quarters at conductor one hundred twenty."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import combinations_with_replacement

import octmultiquarterthird
import octmultisplit
from octmultifivepairbound import lower_root, ROOT, MODE, COND, bound, lists, sign, upper_energy
from octmultimirrorbound import profile
from octmultifourmesh import angular


ENERGY = (30000000, 0, 1327159, 119481119, 34104392, 44817042, 6327368,
          8873764, 8831966, 6569151, 14014899, 9869614, 10268794, 12039125)


def first_three(p):
    data = list(lists(tuple(Q(t, 256) for t in p)))
    a, b, lo, x, y, t, u, *r = (Q(i, 10**7) for i in ENERGY)
    assert bound(data, (), [()], a, b, 1) > lo + Q(1, 10**7)
    ans = x+y+t+sum(2*w-w*w for w in r)
    for i, mass, rays in data:
        h = MODE[i]
        j = x-sum(w*w*sign(h, g) for g, w in enumerate(r, 1))
        k = y+sum(2*w*sign(h, g) for g, w in enumerate(r, 1))

        def ray(l, v, n):
            d = COND[i]
            f = j*l+k*v+t*n
            end = f*(lower_root(d)+int(f<0)*Q(1, ROOT))/d
            if d in (8, 40, 24):
                end -= u*v*(lower_root(Q(8,d))+int(v>0)*Q(1, ROOT))
            return end

        ans += mass*min(ray(*z) for z in rays)
    cap = Q(1, 3)+sum(1/(2*lower_root(i)) for i in (3,5))
    return cap-(ans-8*max(upper_energy(z)+t*z for z in (lo, Q(1, 7)))-Q(1,10**7))/u


def up(n):
    return lower_root(n)+Q(1, ROOT)


def low_cost(order, high, changed=False):
    """Lower bound for the loss on one phase."""
    h = len(order)
    assert h in (1, 2)
    if h == 2:
        mu = (1 if order[0] == order[1] else Q(2, 5)) if high else Q(1, 2)
    else:
        mu = Q(1, 2) if changed else 1
        assert not changed or (order == (2,) and not high)
    result = 0
    for i, d in enumerate((1, 5, 3, 15)):
        b = 6 if i == 3 else 2
        a = [1+mu*(1 if t == i else -1) for t in order]
        if i == 0 and not high:
            if h == 1 and a[0] <= 1:
                loss = (1-a[0])*Q(1,3)
            else:
                loss = Q(2,3)+(sum(a)+2-h)*Q(1,3)-up(8*(sum(x*x for x in a)+2-h))/3
        elif h == 1 and i == 0:
            loss = 1-a[0]
        elif h == 1 and i == 2 and changed:
            loss = 2-(a[0]*up(17)+1)/3
        elif h == 1 and i < 3 and (a[0] <= 1 or (i == 2 and not high)):
            loss = 1-a[0]
        else:
            loss = b-up(b*(sum(x*x for x in a)+b-h))
        result += loss/(up(d) if loss >= 0 else lower_root(d))
    return result/4


def cauchy():
    for h in (1, 2):
        for order in combinations_with_replacement(range(4),h):
            for high in (0, 1):
                for changed in range(1+int(order == (2,) and not high)):
                    target = ((65, 39), (74, 72))[h-1][high]
                    assert low_cost(order, high, changed) > Q(target,1000)


def verify(prefix, src, dst):
    if not __debug__:
        raise SystemExit("Assertions required")
    cauchy()
    rows = [tuple(map(int, s.split())) for s in prefix.read_text().splitlines()]
    data = src.read_bytes()
    assert len(data) == 4456*14
    counts = Counter()
    keep = bytearray()
    for j in range(0, len(data), 14):
        i = int.from_bytes(data[j:j+2], "little")-1
        assert 0 <= i < len(rows)
        p = profile(rows[i])
        assert p[12] in (64, 192)
        if p[12] == 192:
            counts[p] += 1
        else:
            keep.extend(data[j:j+14])
    assert len(counts) == 3 and sum(counts.values()) == 192
    for p in counts:
        if p[16] == -112:
            assert first_three(p) < Q(1, 100)
        else:
            assert p[16] == -80 and angular(p) < Q(93, 2000)

    assert len(keep) == 4264*14
    dst.write_bytes(keep)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    dst = Path(folder.name)/"quarters.bin"
    verify(octmultisplit.projection(), octmultiquarterthird.records(), dst)
    return folder, dst


def records():
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultisevenend
    import octmultipairtwoshift
    assert totals(octmultisplit.projection(), octmultisevenend.records(),
                  records(), octmultipairtwoshift.records()) == (5770, 45, 19, 19)
    print("Conductor 120. The primitive mass three quarters at 120 excludes all 192 lifts.")


if __name__ == "__main__":
    run()
