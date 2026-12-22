"""The profile with masses 1/4 and 1/2 at twelve and sixty."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultiquarterframe
import octmultisplit
from octmultimirrorbound import profile
from octmultifourmesh import angular


def unit_check():
    from itertools import product
    rad = (1, 3, 5, 15)
    for p in product(range(-7, 8), range(-9, 10), range(-4, 5)):
        x = [1, 0, 0, 0]
        for i, (n, b) in enumerate(zip(p, (3, 5, 5)), 1):
            s = 1 if n > 0 else -1
            for _ in range(abs(n)):
                x = [b*x[k]+s*rad[(k ^ i) & i]*x[k ^ i] for k in range(4)]
        if x[1] or x[3]:
            assert (480*(5*x[2])**2 + 1200*(3*x[1])**2
                    + 225*(15*x[3])**2 >= 1000*x[0]**2)
        for d in (3, 15):
            if not any(t != d and v for t, v in zip(rad[1:], x[1:])):
                continue
            assert sum(g*max(0, 932*t*abs(v)-1000*(t == d)*abs(x[0]))**2
                       for g, t, v in zip((577, 447, 258), rad[1:], x[1:])) >= 136*10**6*x[0]**2


def verify(prefix, src, dst):
    if not __debug__:
        raise SystemExit("Assertions required")
    unit_check()
    rows = [tuple(map(int, s.split())) for s in prefix.read_text().splitlines()]
    data = src.read_bytes()
    assert len(data) == 4576*14
    cut, used, keep = set(), set(), bytearray()
    for j in range(0, len(data), 14):
        a = data[j:j+14]
        i = int.from_bytes(a[:2], "little")-1
        assert 0 <= i < len(rows)
        p = profile(rows[i])
        if p[4] == 128:
            assert p[2] == p[12] == 64
            cut.add(p)
        else:
            keep.extend(a)
            used.add(i)
    assert len(cut) == 1 and angular(cut.pop()) < Q(17, 2000)
    assert len(keep) == 4456*14 and len(used) == 36
    assert len({rows[i][0] for i in used}) == 12
    assert len({rows[i][20:] for i in used}) == 13
    dst.write_bytes(keep)


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    dst = Path(folder.name)/"third.bin"
    verify(octmultisplit.projection(), octmultiquarterframe.records(), dst)
    return folder, dst


def records():
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultisevenpeak
    import octmultipairtransport
    assert totals(octmultisplit.projection(), octmultisevenpeak.records(),
                  records(), octmultipairtransport.records()) == (20196, 162, 67, 69)
    print("Conductor 120. A half mass at sixty is excluded on the primitive quarter list.")


if __name__ == "__main__":
    run()
