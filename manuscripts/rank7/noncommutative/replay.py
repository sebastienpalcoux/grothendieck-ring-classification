"""Replay the article's finite certificates. Pass --raw for the GMP path check."""
import argparse
from collections import Counter
from decimal import Decimal
import json
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'certificates'


def run(script, *arguments, **options):
    return subprocess.run([sys.executable, str(DATA / script), *arguments],
                          check=True, cwd=DATA, **options)


def check_printed_dimensions(source):
    rings = json.loads((DATA / 'fusion_rings.json').read_bytes())
    entries = rings[-1]['dimensions']
    appendix = source.decode().split(r'\label{app:exceptional-fusion}', 1)[1]
    table = appendix.split(r'\end{array}', 1)[0]
    indices = 'i&' + '&'.join(str(i) for i in range(len(entries)))
    assert indices + r'\\' in table
    assert 'd_i&' + '&'.join(entries).replace('phi', r'\phi') + r'\\' in table

    sqrt5 = Decimal(5).sqrt()
    phi = (1 + sqrt5) / 2
    values = []
    constant = linear = 0
    for entry in entries:
        match = re.fullmatch(r'(\d+)(?:\+(\d+)phi)?', entry)
        a, b = int(match[1]), int(match[2] or 0)
        values.append(a + b * phi)
        constant += a*a + b*b
        linear += 2*a*b + b*b
    assert values == sorted(values)
    rounded = [f'{x:.6f}' if x != 1 else '1' for x in values]
    assert (r'\text{approx.}&' + '&'.join(rounded)) == table.splitlines()[-1]
    half, rem = divmod(linear, 2)
    assert rem == 0
    total = constant + linear * phi
    assert (rf'D=\sum_{{i=0}}^6 d_i^2={constant}+{linear}\phi='
            rf'{constant+half}+{half}\sqrt5\approx {total:.6f}.') in appendix


def check_printed_restrictions(source):
    """Compare each restriction and twist in Theorem 8.1 with the exact datum."""
    datum = json.loads((DATA / 'modular_datum.json').read_bytes())
    expected = Counter((tuple(row), exponent) for row, exponent in
                       zip(datum['restriction'], datum['twist_exponents'], strict=True))
    table = source.decode().split(r'\label{thm:perfectexceptionalcenter}', 1)[1]
    table = table.split(r'\begin{array}', 1)[1].split(r'\end{array}', 1)[0]
    powers = {'1': 0, 'i': 15, '-i': 45, r'\zeta': 12, r'\zeta^{-1}': 48,
              r'\zeta^2': 24, r'\zeta^{-2}': 36, r'\omega': 20, r'\omega^2': 40}
    mixed = r'2\text{ copies of each }\omega^{\pm1}\zeta^{\pm1}'
    actual = Counter()
    named = {}
    for row in table.split(r'\hline', 1)[1].strip().split(r'\\'):
        label, coordinates, phases = (cell.strip() for cell in row.split('&'))
        assert re.fullmatch(r'\(\d+,\d+,\d+,\d+\)', coordinates)
        restriction = tuple(map(int, coordinates[1:-1].split(',')))
        if label:
            assert label not in named and phases == '1'
            named[label] = restriction
        for raw in phases.split(','):
            phase = raw.strip().replace(r'\quad', '').strip()
            if phase == mixed:
                for third in (-20, 20):
                    for fifth in (-12, 12):
                        actual[restriction, (third + fifth) % 60] += 2
            else:
                actual[restriction, powers[phase]] += 1
    assert named == {label: tuple(datum['restriction'][i])
                     for i, label in enumerate(('1', 'Q', 'B', 'C', 'Y'))}
    assert actual == expected, 'The printed central restrictions and twists differ from the exact data.'


def read_entry(expression):
    """Convert a printed value to coordinates in the stored (1, phi) basis."""
    if expression == r'\cdot':
        return (0, 0, 0)
    constant = sqrt5 = imaginary = 0
    for term in re.findall(r'[+-]?[^+-]+', expression):
        sign = -1 if term.startswith('-') else 1
        value = term.lstrip('+-')
        if value in ('30i', 'u', 'v'):
            assert imaginary == 0
            imaginary = sign * ('', '30i', 'u', 'v').index(value)
        elif value.endswith('s'):
            sqrt5 += sign * int(value[:-1] or '1')
        else:
            constant += sign * int(value)
    return constant - sqrt5, 2*sqrt5, imaginary


def check_printed_modular_table(printed):
    """Expand the two printed tables using symmetry and duality on either index."""
    datum = json.loads((DATA / 'modular_datum.json').read_bytes())
    dual, twists, entries = {}, {}, {}
    for block in printed.decode().split(r'\begin{array}')[1:]:
        header, *rows = block.split(r'\end{array}')[0].splitlines()[1:]
        fields = header.split(r'\\')[0].split('&')
        with_labels = fields[:4] == ['j', 'j^*', 'k_j', 'h_j']
        offset = 4 if with_labels else 1
        columns = list(map(int, fields[offset:]))
        for line in rows:
            cells = line.removesuffix(r'\\').split('&')
            i = int(cells[0])
            if with_labels:
                j, exponent = int(cells[1]), int(cells[2])
                assert int(cells[3]) == datum['restriction'][i][1] == datum['restriction'][j][1]
                dual[i], dual[j] = j, i
                twists[i] = twists[j] = exponent
            values = cells[offset:]
            expected = [c for c in columns if c <= i]
            assert len(values) == len(expected)
            for j, value in zip(expected, values):
                assert (i, j) not in entries
                entries[i, j] = read_entry(value)

    count = len(datum['dual'])
    assert [dual[i] for i in range(count)] == datum['dual']
    assert [twists[i] for i in range(count)] == datum['twist_exponents']
    for i in range(count):
        for j in range(count):
            ri, rj = min(i, dual[i]), min(j, dual[j])
            a, b, imaginary = entries[max(ri, rj), min(ri, rj)]
            if (i != ri) != (j != rj):
                imaginary = -imaginary
            index = datum['lower_triangle'][max(i, j)][min(i, j)]
            assert [a, b, imaginary] == datum['entry_key'][index], (i, j)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw', action='store_true', help='also use uncompressed path coordinates (C++17 and GMP)')
    args = parser.parse_args()
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        raise SystemExit('The exact checks require Python assertions. Unset PYTHONOPTIMIZE and run without -O.')
    for script in ('ring_tables.py','verify.py','center_types.py','even_rank.py','modular_datum.py'):
        print(f'Checking {script}', flush=True)
        run(script)
    table = run('render_table.py', capture_output=True).stdout
    source = (ROOT / 'Noncommutative_Rank_7.tex').read_bytes()
    check_printed_dimensions(source)
    check_printed_restrictions(source)
    begin = b'% BEGIN GENERATED MODULAR TABLE\n'
    end = b'% END GENERATED MODULAR TABLE\n'
    assert source.count(begin) == source.count(end) == 1
    printed = source.split(begin, 1)[1].split(end, 1)[0]
    assert table == printed, 'The printed modular appendix differs from the exact dataset.'
    check_printed_modular_table(printed)
    fusion = source.split(b'% BEGIN EXCEPTIONAL FUSION MATRICES\n')[1].split(
        b'% END EXCEPTIONAL FUSION MATRICES\n')[0]
    matches = re.findall(rb'N_(\d+)=\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}', fusion, re.S)
    tensor = json.loads((DATA / 'candidate.json').read_bytes())
    assert [int(index) for index, _ in matches] == list(range(1, 7))
    for index, body in matches:
        rows = [[int(n) for n in row.split(b'&')] for row in body.strip().split(b'\\\\')]
        assert rows == tensor[int(index)], f'Incorrect printed fusion matrix N_{int(index)}'
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        cells = work / 'cells.json'
        run('connection57.py',cells)
        assert json.loads(cells.read_bytes()) == json.loads((DATA/'connection57.json').read_bytes())
        run('flat_transport.py',cells)
        if args.raw:
            source = work/'graph.txt'
            executable = work/'flat_exact'
            run('path_check/flat_graph.py', cells, source)
            subprocess.run(['c++','-O3','-std=c++17',str(DATA/'path_check'/'flat_exact.cpp'),
                            '-lgmpxx','-lgmp','-o',executable],check=True)
            with source.open('rb') as edges:
                result = subprocess.run([executable], stdin=edges, check=True,
                                        stdout=subprocess.PIPE, text=True)
            counts = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
            assert [(root, length) for root, length, _, _ in counts] == [
                (root, length) for root in (0, 7) for length in range(2, 6)]
            assert all((off_block, consistency) == (110000, 67401)
                       for _, length, off_block, consistency in counts if length == 5)
            print(result.stdout, end='', flush=True)
    run('tang_comparison.py', DATA / 'modular_datum.json')
    print('All requested exact checks passed.',flush=True)


if __name__ == '__main__':
    main()
