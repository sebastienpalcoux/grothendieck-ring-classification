"""First rotation coordinates on the final profiles with losses."""
from functools import lru_cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultisplit

import octmultisevenloss


def columns(blob):
    assert len(blob) == 14*3456
    return {tuple(t-32 for t in blob[k+2:k+8]) for k in range(0, len(blob), 14)}


def verify(source):
    expected = {(0, 4*e, 4, 32*u, 4*v, 32*w)
                for e, u, v, w in product((-1, 1), (-1, 0, 1),
                                          range(-5, 6, 2), (-1, 0, 1))
                if abs(u)+abs(w) == 1}
    assert columns(source.read_bytes()) == expected and len(expected) == 48


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions are required")
    verify(octmultisevenloss.records())
    folder = TemporaryDirectory()
    dst = Path(folder.name) / "closed.bin"
    dst.write_bytes(b"")
    return folder, dst


def records():
    return _data()[1]


def run():
    from octmultibranches import totals
    import octmultiquarterthird
    import octmultipairfive
    assert totals(octmultisplit.projection(), records(),
                  octmultiquarterthird.records(), octmultipairfive.records()) == (7042, 63, 20, 23)
    print("Conductor 120. Parity excludes the last 3456 lifts in the branch with losses.")


if __name__ == "__main__":
    run()
