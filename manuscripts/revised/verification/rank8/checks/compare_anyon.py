"""External comparison only. This file is deliberately outside run.py.

python3 checks/compare_anyon.py --online
or give a directory containing manifest.json, 003.json, 004.json, 007.json,
017.json, 023.json, details20.gz and details42.gz as the sole argument.
The public inputs are identified by hashes below or in the manifest.
"""
from fractions import Fraction
from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
from collections import Counter
import gzip
import json
import re
import sys

BASE = 'https://anyonatlas.org/data-v2-compact/'
ROOT = 'p-a9cbe6689c07383d/catalog/bosonic/'
STAMP = '?v=50aa2c6e52b921c12c7f'
DIR = Path(__file__).resolve().parents[1]
MAPS = {
    20: [0,7,18,11,19,12,14,13,15,17,1,10,8,9,4,2,3,5,6,16],
    42: [0,36,19,28,29,20,21,22,4,5,23,24,25,26,41,8,1,27,31,30,2,40,32,33,
         3,39,13,14,34,38,16,15,35,37,11,12,18,6,10,9,17,7]
}
PACKS = {
    20: ('00145','B20-02148','c2b78371fa4a5d7348047778800527e3b4cf34604c05cb7c42183d83f9360a73'),
    42: ('03945','B42-27252','ebbb879a033695e8c4c2c44dfd809109695726250607c93a45464976f37d98ed')
}


def get(source, path, filename, digest):
    if source == '--online':
        with urlopen(BASE+path, timeout=90) as r:
            raw = r.read()
    else:
        raw = (Path(source)/filename).read_bytes()
    if raw.startswith(b'\x1f\x8b'):
        raw = gzip.decompress(raw)
    assert sha256(raw).hexdigest() == digest, ('edition changed', path)
    return json.loads(raw)


def scaled(expr, c, n):
    # Multiply the unnormalized Atlas entry by the manuscript scale times
    # S[0,0]. Reduce the result modulo Phi_7 or Phi_96, as appropriate.
    v = [0]*(2*n)
    for piece in expr.replace(' ','').replace('-','+-').split('+'):
        if not piece:
            continue
        m = re.fullmatch(r'(-?)(?:(\d+)\*?)?(?:E\((\d+/\d+)\))?',piece)
        assert m and (m[2] or m[3]), piece
        a = (-1 if m[1] else 1)*int(m[2] or 1)
        e = n*Fraction(m[3] or '0')
        assert e.denominator == 1
        for j, x in enumerate(c):
            v[int(e)%n+j] += x*a
    f = [1]*7 if n == 7 else [1]+[0]*15+[-1]+[0]*15+[1]
    while len(v) >= len(f):
        t = v[-1]
        for j, x in enumerate(f):
            v[j-len(f)] -= x*t
        v.pop()
    return v


def match(source, r):
    pack, key, digest = PACKS[r]
    data = get(source, ROOT+'detail-packs/%d/%s.json.gz'%(r,pack)+STAMP,
               'details%d.gz'%r,digest)
    atlas = next(x for x in data['records'] if x['id'] == key)
    if r == 20:
        file, S, T, n, m = 'A1-centralizer','S_times_24','twists',96,96
    else:
        file, S, T, n, m = 'B2-center','S56','T14',7,14
    ours = json.loads((DIR/(file+'.json')).read_text())
    p = MAPS[r]
    assert sorted(p) == list(range(r)) and p[0] == 0
    for i, a in enumerate(p):
        assert Fraction(atlas['twistPhaseFractions'][a]) == Fraction(ours[T][i],m)
        for j, b in enumerate(p):
            assert scaled(atlas['sMatrix'][a][b],ours[S][0][0],n) == ours[S][i][j]
    algebras = atlas['condensation']['algebras']
    w = 4 if r == 20 else 8
    marked = [int(x in p[:w]) for x in range(r)]
    assert any(a['multiplicities'] == marked for a in algebras)
    weight = sum(a['multiplicities'].count(1) == w and
                 max(a['multiplicities']) == 1 for a in algebras)
    assert weight == (1 if r == 20 else 35)
    print(key, 'exact S and T, marked object', sorted(p[:w]), 'candidates of this shape', weight)


def run(source):
    man = get(source,'catalog/manifest.json','manifest.json',
              'c02b7b5b5182511c5ebb2dfbe3d0697f04980d0384fb309821088ff89f28a228')
    kind = man['kinds']['bosonic']
    for r in (20,22,26,36,42):
        rows = []
        for part in kind['coreParts']:
            if part['firstRank'] <= r <= part['lastRank']:
                d = get(source,part['file']+STAMP,'%03d.json'%part['part'],part['sha256'])
                rows += [dict(zip(d['fields'],x)) for x in d['rows']]
        rows = [x for x in rows if x['rank'] == r]
        assert len(rows) == len({x['id'] for x in rows}) == kind['ranks'][r-1]['count']
        high = max(x['largestFusionCoefficient'] for x in rows)
        print('Rank',r,'records',len(rows),'maximum fusion coefficient',high)
        if r == 26:
            h = Counter(x['frobeniusSchurExponent'] for x in rows)
            assert len(rows) == 3000 and h[156] == 0 and high == 16
            assert max(x['frobeniusPerronGlobalDimension'] for x in rows) < 21868690
            print('Orders at rank 26',sorted(h))
            data = json.loads((DIR/'Q24-center.json').read_text())
            from math import gcd
            assert gcd(156,*data['twists']) == 1
            for x in data['options']:
                assert max(max(max(v) for v in C) for C in x['N']) == 100
        if r == 22:
            assert max(x['frobeniusPerronGlobalDimension'] for x in rows) < 325182
        if r == 36:
            assert high == 88
        if r in PACKS:
            match(source,r)


if __name__ == '__main__':
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit(__doc__)
    run(sys.argv[1])
