"""Reproduce the exact quadratic classification for 1650 < FPdim <= 3500."""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import subprocess

from sympy import zeros
from verify import BASE, X, classify, matrices, verify_indicators

INTERVALS = [(1650, 2500), (2500, 3500)]
COUNTS = [(592693, 28016, 122), (1393914, 66787, 510)]


def reason_for(tensor):
    invertibles = [i for i, values in enumerate(zip(tensor[4:16:2],tensor[5:16:2])) if values == (2,0)]
    if len(invertibles) == 4:
        return 'four invertibles'
    # Rational simple dimensions span the integral subcategory if closed.
    integral = [i for i, radical in enumerate(tensor[5:16:2]) if radical == 0]
    if len(integral) == 5 and any(tensor[4+2*i] != 2 for i in integral):
        fusion = matrices(tensor)
        exterior = next(i for i in range(6) if i not in integral)
        assert all(fusion[i][j, exterior] == 0 for i in integral for j in integral)
        return 'nonpointed rank five'
    reason = classify(tensor)
    if reason != 'indicator':
        return reason
    # Above 1650 a Galois conjugate is positive. Central induction
    # therefore requires D/f to be integral for every rational codegree f.
    fusion = matrices(tensor)
    gram = sum((matrix*matrix.T for matrix in fusion),zeros(6))
    field,trace,gap = tensor[:3]
    norm = (trace**2-field*gap**2)//4
    for factor,_ in gram.charpoly(X).as_poly().factor_list()[1]:
        if factor.degree() == 1:
            codegree = int(-factor.TC())
            if trace%codegree or norm%(codegree**2):
                return 'positive central induction'
    return reason


def verify_band(lines, certificates):
    counts = Counter()
    used = set()
    for line in lines:
        tensor = tuple(map(int, line.split()))
        assert len(tensor) == 57
        reason = reason_for(tensor)
        counts[reason] += 1
        if reason == 'indicator':
            number = verify_indicators(tensor, certificates[tensor])
            print(f'Trace {tensor[1]}, multiplicity {tensor[3]}: {number} indicator columns.', flush=True)
            used.add(tensor)
        else:
            assert reason in {'three pairs','trace 1344','three invertibles','two fixed','four fixed','four invertibles','field','d-number','projection','induction','positive central induction','rank four','nonpointed rank five'}
    return counts, used


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tensors', nargs=2, type=Path, help='replay the final tests on two saved enumeration outputs')
    args = parser.parse_args()
    packets = [json.loads(p.read_text()) for p in sorted((BASE/'upper').glob('rays_*.json'))]
    certificates = {tuple(packet['tensor']):packet['rays'] for packet in packets}
    used = set()
    with TemporaryDirectory() as folder:
        binary = Path(folder)/'enumerate'
        if not args.tensors:
            subprocess.run(['c++','-O3','-std=c++17',str(BASE/'enumerate.cpp'),'-o',str(binary)],check=True)
        for ix, bounds in enumerate(INTERVALS):
            if args.tensors:
                lines = args.tensors[ix].read_text().splitlines()
            else:
                result = subprocess.run([binary,*map(str,bounds)],capture_output=True,text=True,check=True)
                lines = result.stdout.splitlines()
                counts = tuple(map(int,result.stderr.split()))
                assert counts == COUNTS[ix]
                print(bounds, 'dimension vectors, compatible vectors and tensors', counts, flush=True)
            assert len(lines) == COUNTS[ix][2]
            reasons, seen = verify_band(lines,certificates)
            used.update(seen)
            print(bounds, dict(sorted(reasons.items())), flush=True)
    assert used == set(certificates)
    print('All quadratic tensors in the interval have been excluded.',flush=True)


if __name__ == '__main__':
    main()
