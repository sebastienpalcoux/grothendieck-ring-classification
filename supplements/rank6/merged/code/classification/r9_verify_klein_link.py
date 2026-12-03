"""Reconstruct the rank-56 Morita context and the rank-12 Ising extension.

Use --spectrum for an exact exhaustive triangular-prism spectrum check.
The optional check requires a C++17 compiler. All arrays have integer entries.
"""
import argparse
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


def locate(name):
    here = Path(__file__).resolve().parent
    for directory in (here, here.parent, here / "source", here / "classification",
                      here / "source" / "classification"):
        if (directory / name).is_file():
            return directory / name
    raise FileNotFoundError(name)


def verify_axioms(tensor, dual):
    for i, j, k in np.argwhere(tensor):
        assert tensor[i, j, k] == tensor[dual[i], k, j] == tensor[k, dual[j], i]
    # Keep the four-index contractions to a single three-index slice in RAM.
    for i in range(len(tensor)):
        left = np.einsum("bx,xcd->bcd", tensor[i], tensor)
        right = np.einsum("bcx,xd->bcd", tensor, tensor[i])
        assert np.array_equal(left, right)


def linking_ring():
    data = json.loads(locate("klein_rank26_reconstruction.json").read_text())
    base = np.array(data["fusion_rules"])
    census = json.loads(locate("rank6_atlas_crosswalk.json").read_text())
    klein = np.array(next(r["N"] for r in census["unresolved"] if r["id"] == "R6_4_155"))
    gram = np.eye(26, dtype=int) + base[23] + base[25]
    first = gram[[1, 2, 5, 0]]
    rest = gram - first.T @ first
    restriction = np.vstack((first, rest[16], rest[18]))
    assert np.array_equal(restriction.T @ restriction, gram)
    assert (restriction >= 0).all()

    left_action = np.einsum("ib,ijk->bjk", restriction, klein)
    for i, j in product(range(26), repeat=2):
        product_action = np.tensordot(base[i, j], left_action, axes=1)
        assert np.array_equal(left_action[i] @ left_action[j], product_action)

    semion = klein[4].argmax(axis=1)
    def representative(i, j):
        return min((i, j), (semion[i], semion[j]))
    labels = sorted({representative(i, j) for i, j in product(range(6), repeat=2)})
    index = {label: i for i, label in enumerate(labels)}
    assert len(labels) == 18 and all(semion[i] != i for i in range(6))
    end = np.zeros((18, 18, 18), dtype=np.int32)
    right_action = np.array([klein[a] @ klein[b] for a, b in labels])
    for i, (a, b) in enumerate(labels):
        for j, (c, d) in enumerate(labels):
            for k, ell in product(range(6), repeat=2):
                end[i, j, index[representative(k, ell)]] += klein[a, c, k] * klein[d, b, ell]
    dual_base = np.array(data["duality"])
    dual_klein = klein[:, :, 0].argmax(axis=1)
    dual_end = [index[representative(dual_klein[a], dual_klein[b])] for a, b in labels]
    b, m, o, e = (np.arange(start, stop) for start, stop in ((0, 26), (26, 32), (32, 38), (38, 56)))
    tensor = np.zeros((56, 56, 56), dtype=np.int32)
    tensor[np.ix_(b, b, b)] = base
    tensor[np.ix_(b, m, m)] = left_action
    tensor[np.ix_(m, o, b)] = left_action.transpose(2, 1, 0)
    tensor[np.ix_(o, b, o)] = left_action[dual_base].transpose(1, 0, 2)
    tensor[np.ix_(e, e, e)] = end
    tensor[np.ix_(m, e, m)] = right_action.transpose(1, 0, 2)
    tensor[np.ix_(o, m, e)] = right_action.transpose(1, 2, 0)
    tensor[np.ix_(e, o, o)] = right_action[dual_end]
    dual = np.concatenate((dual_base, o, m, e[dual_end])).astype(np.int32)
    return tensor, dual


def ising_extension():
    # Normal monomials u S^i Q^j. Bits 0 and 1 of u are the h and g exponents.
    monomials = ([(u, 0, 0) for u in range(4)] + [(u, 1, 1) for u in (0, 2)] +
                 [(u, 1, 0) for u in (0, 2)] + [(u, 0, 1) for u in range(4)])
    @lru_cache(maxsize=None)
    def expand(u, i, j):
        if i >= 2:
            return expand(u, i-2, j) + expand(u ^ 1, i-2, j)
        if j >= 2:
            return (expand(u ^ 2, i, j-2) + 2 * expand(u, i+1, j-1) +
                    2 * expand(u ^ 2, i+1, j-1))
        v = np.zeros(12, dtype=np.int32)
        v[monomials.index((u & 2 if i else u, i, j))] = 1
        return v
    tensor = np.stack([[expand(u ^ v, i+j, a+b) for v, j, b in monomials]
                       for u, i, a in monomials])
    assert (tensor[:, :, 0].sum(axis=1) == 1).all()
    return tensor, tensor[:, :, 0].argmax(axis=1).astype(np.int32)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectrum", action="store_true")
    options = parser.parse_args()
    with TemporaryDirectory() as work:
        path = Path(work)
        if options.spectrum:
            subprocess.run(["c++", "-std=c++17", "-O3", locate("r9_klein_spectrum.cpp"),
                            "-o", path / "spectrum"], check=True)
        for builder in (linking_ring, ising_extension):
            tensor, dual = builder()
            verify_axioms(tensor, dual)
            print(f"Verified rank-{len(dual)} multiplication, associativity and duality.", flush=True)
            if options.spectrum:
                tensor.tofile(path / "tensor")
                dual.tofile(path / "dual")
                subprocess.run([path / "spectrum", path / "tensor", path / "dual",
                                str(len(dual))], check=True)


if __name__ == "__main__":
    main()
