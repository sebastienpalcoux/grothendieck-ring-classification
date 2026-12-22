"""Count the two weights of the discrepancy difference at (2,7)."""
from collections import Counter
from functools import lru_cache

from octmultipairshapes import shapes


def select(lists):
    assert len(lists) == 63
    rows = Counter()
    keep = []
    for u in lists:
        assert u.count(18) % 2 == 0
        h = 2*u.count(23) + 4*u.count(40)
        rows[29 in u, h] += 1
        if h % (8 if 29 in u else 16) == 0:
            assert h == 0 and 39 in u
            keep.append(u)
    assert rows == Counter({(False, 0): 13, (False, 4): 23,
                            (False, 8): 13, (False, 12): 12,
                            (True, 0): 1, (True, 4): 1})
    assert len(keep) == 14
    return tuple(keep)


@lru_cache(maxsize=1)
def reduced():
    return select(shapes())


def run():
    if not __debug__:
        raise SystemExit("Assertions required")
    assert len(reduced()) == 14
    print("Conductor 120. Every half entry at (2,7) has n=4, leaving 14 lists.")


if __name__ == "__main__":
    run()
