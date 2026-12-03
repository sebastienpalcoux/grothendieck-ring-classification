"""Enumerate and exclude the trace-4680 packet with profile (4,4,9,9)."""
import json
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ENGINE = next(p / 'quadratic_window' for p in (HERE, HERE.parent / 'classification')
              if (p / 'quadratic_window' / 'enumerate.cpp').is_file())
sys.path.insert(0, str(ENGINE))
from verify import matrices, verify_indicators


def main():
    x = sp.Symbol('x')
    wanted = sp.Poly((x-4)**2 * (x-9)**2 * (x*x-4680*x+16848), x)
    certificates = json.loads((HERE / 'quadratic_13_4680_rays.json').read_text())
    by_tensor = {tuple(row['tensor']): row['rays'] for row in certificates}
    seen = set()
    with TemporaryDirectory() as folder:
        binary = Path(folder) / 'enumerate'
        run(['c++', '-O3', '-std=c++17', str(ENGINE / 'enumerate.cpp'),
             '-o', str(binary)], check=True)
        output = run([binary, '4500', '4700', '13', '4680', '1296'],
                     capture_output=True, text=True, check=True)
    assert tuple(map(int, output.stderr.split())) == (44, 30, 232)
    lines = output.stdout.splitlines()
    assert len(lines) == 232
    for line in lines:
        tensor = tuple(map(int, line.split()))
        matrices_ = matrices(tensor)
        gram = sum((m*m.T for m in matrices_), sp.zeros(6))
        if gram.charpoly(x).as_poly() != wanted:
            continue
        assert tensor not in seen and tensor in by_tensor
        seen.add(tensor)
        cols = verify_indicators(tensor, by_tensor[tensor])
        expected = {(17, True):247, (17, False):559, (18, True):465, (18, False):1012}
        assert cols == expected[tensor[3], tensor[16:22]==tuple(range(6))]
        print('Multiplicity', tensor[3], 'dual', tensor[16:22], ':', cols, 'columns.')
    assert len(seen) == 4 and seen == by_tensor.keys()
    print('All four trace-4680 tensors are excluded.')


if __name__ == '__main__':
    main()
