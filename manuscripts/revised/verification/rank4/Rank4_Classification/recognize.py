"""Exact cross-check of both rank-four recognition theorems and the weaker (a,b) test.

The first two tests have hand proofs in recognition.tex. This program uses no
classification restrictions other than the fifteen target invariant values.
It also computes all false positives for the pair (a,b) on abstract rings.
"""

from itertools import combinations_with_replacement, permutations, product
from math import isqrt
from pathlib import Path
from argparse import ArgumentParser
from verify import (INDEX, TRIPLES, catalogue, canonical, decode, diagnostics,
                    invariants, require, encode)
import json


def orbits(a):
    """Orbits of the ten coordinates under simultaneous duality.

    For each orbit, record how often it occurs at each fixed first index
    of the symmetric tensor, leaving out all entries involving the unit.
    The sum of the three weights is the multiplicity for the cube sum.
    """
    dual = (0,1,2,3) if a==4 else (0,1,3,2)
    def flip(triple):
        return tuple(sorted(dual[i] for i in triple))
    result = []
    for t in TRIPLES:
        if flip(t)<t:
            continue
        orbit = set((t,flip(t)))
        places = [TRIPLES.index(v) for v in orbit]
        weight = [sum(tuple(sorted((i,j,k))) in orbit for j,k in product((1,2,3),repeat=2))
                  for i in (1,2,3)]
        result.append((places,weight))
    # The diagonal variables with weight one are chosen last.
    return sorted(result,key=lambda block:-sum(block[1]))


def tensors(a, exponent, target):
    """Assign entries by solving additive constraints with nonnegative terms.

    Exponent 3 uses all 27 entries together. Exponents 1 and 2 constrain
    each 3 by 3 slice separately. Unit terms are already subtracted.
    """
    blocks = orbits(a)
    if exponent==3:
        blocks = [(ix,[sum(w)]) for ix,w in blocks]
    digits = [None]*10
    def visit(n, remainder):
        if n==len(blocks):
            if not any(remainder):
                yield decode(digits,a)
            return
        ix, weights = blocks[n]
        limit = min(r//m for r,m in zip(remainder,weights) if m)
        for x in range(limit+1):
            v = x**exponent
            if v>limit:
                break
            for j in ix:
                digits[j] = x
            if all(r==m*v or any(w[k] for _,w in blocks[n+1:])
                   for k,(r,m) in enumerate(zip(remainder,weights))):
                yield from visit(n+1,[r-m*v for r,m in zip(remainder,weights)])
    yield from visit(0,target)


def associative(t):
    # Commutativity is built in, so associativity is equivalent to commuting matrices.
    for i,j in [(1,2),(1,3),(2,3)]:
        for k,l in product(INDEX,repeat=2):
            if sum(t[i][k][r]*t[j][r][l] - t[j][k][r]*t[i][r][l] for r in INDEX):
                return False
    return True


def assignments(a, profile):
    if a==4:
        yield profile
    else:
        # Fix the dual pair at positions 2 and 3.
        yield from sorted(p for p in set(permutations(profile)) if p[1]==p[2])


def targets(row, exponent):
    a = row['self_dual_simples']
    if exponent==3:
        h = row['cube_sum_times_a']
        for duality_type in (2,4):
            if h%duality_type==0 and h//duality_type>=16:
                yield duality_type,[h//duality_type-10]
        return
    if exponent==2:
        profiles = [row['sorted_nonunit_norms_squared']]
    else:
        # Write W^2=4+sum r_i X_i. Then r_i=sum_{j,k}N_ij^k >= 4
        # by reciprocity and nonvanishing of every product.
        b = row['end_W_squared']
        profiles = [p for p in combinations_with_replacement(range(4,isqrt(b-16)+1),3)
                    if sum(r*r for r in p)==b-16]
    for profile in profiles:
        for p in assignments(a,profile):
            yield a,[x-2 for x in p]


def check_table(rows):
    source = Path(__file__).with_name('recognition.tex').read_text(encoding='utf-8')
    lines = [s for s in source.splitlines() if s and s[0].isdigit() and ' & ' in s]
    require(len(lines)==15, 'number of lines in recognition table')
    for row, line in zip(rows,lines):
        L = ','.join(map(str,row['sorted_nonunit_norms_squared']))
        fields = [str(row['row']),row['model_tex'],str(row['self_dual_simples']),
                  '$('+L+')$',str(row['cube_sum_times_a']),r'\digits{'+row['digits']+'}']
        require(line == ' & '.join(fields)+r'\\', ('recognition table',row['row']))


def exhaustive(rows):
    check_table(rows)
    for exponent, name in ((3,'h'),(2,'squared norms and a'),(1,'(a,b)')):
        tried = {2:0,4:0}
        accepted = 0
        extras = []
        for row in rows:
            classes = set()
            for a, goal in targets(row,exponent):
                for t in tensors(a,exponent,goal):
                    tried[a] += 1
                    if not associative(t):
                        continue
                    _, _, aa, b = invariants(t)
                    lengths, h = diagnostics(t,aa)
                    require(a==aa, 'duality type')
                    if exponent==3:
                        require(h==row['cube_sum_times_a'], 'h')
                    if exponent==2:
                        require(lengths==row['sorted_nonunit_norms_squared'], 'squared norms')
                    if exponent==1:
                        require(b==row['end_W_squared'], 'b')
                    key = canonical(t)
                    if key!=canonical(row['N']) and key not in classes:
                        extras.append((row['row'],encode(t)))
                    classes.add(key)
            require(canonical(row['N']) in classes, ('missing row',row['row']))
            accepted += len(classes)
        print(f"{name}: {tried[4]} self-dual and {tried[2]} dual-pair tensors before associativity.")
        print(f"  {accepted} based classes for the fifteen target values.")
        require((tried[4],tried[2]) == {3:(5592,160),2:(66,10),1:(3640,27)}[exponent],
                'tensor enumeration count')
        if exponent==1:
            print('  Additional classes (row sharing the pair, tensor digits in a chosen order):')
            print(' ',extras)
            expected = [(7,'0000100202'),(11,'0001011323'),(12,'0000100404'),(12,'0000101313')]
            def keys(items):
                return sorted((i,canonical(decode(t,4))) for i,t in items)
            require(keys(extras)==keys(expected), 'collisions of (a,b)')
        else:
            require(not extras, ('unintended matches',extras))


def match(t, rows):
    """Validate an arbitrary fusion tensor before testing either recognition rule."""
    if isinstance(t,dict):
        t = t.get('N')
    def shaped(z,k):
        if k==0:
            return type(z) is int and z>=0
        return type(z) is list and len(z)==4 and all(shaped(v,k-1) for v in z)
    require(shaped(t,3), 'Expected a 4 x 4 x 4 tensor of nonnegative integers')
    unit = [i for i in INDEX if all(t[i][j][k]==int(j==k) for j,k in product(INDEX,repeat=2))]
    require(len(unit)==1, 'Expected exactly one left unit')
    def relabel(p):
        return [[[t[i][j][k] for k in p] for j in p] for i in p]
    u = unit[0]
    r = relabel(unit+[i for i in INDEX if i!=u])
    _,_,a,b = invariants(r)
    L,h = diagnostics(r,a)
    print('Valid fusion ring. (a,b) =', (a,b), '   Sorted L =', L, '   h =', h)
    found = [e for e in rows if e['cube_sum_times_a']==h]
    direct = [(e,p) for e in rows for p in permutations(INDEX)
              if p[0]==u and relabel(p)==e['N']]
    require([e['row'] for e in found]==sorted({e['row'] for e,_ in direct})
            ==[e['row'] for e in rows if e['self_dual_simples']==a
               and e['sorted_nonunit_norms_squared']==L], 'comparison with direct matching')
    if not found:
        print('No categorification over C by the rank-four classification.')
        return
    e, p = direct[0]
    print(f"Row {e['row']}. {e['model']}. Input indices for 1, X, Y, Z = {p}.")


def main():
    parser = ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--match',type=Path,metavar='FILE',help='test an input tensor in JSON')
    group.add_argument('--digits',nargs=2,metavar=('A','T'),help='test a duality type and ten digits')
    options = parser.parse_args()
    rows = catalogue()
    if options.match or options.digits:
        try:
            t = (json.loads(options.match.read_text(encoding='utf-8')) if options.match
                 else decode(options.digits[1],int(options.digits[0])))
            match(t,rows)
        except (ValueError,OSError) as ex:
            parser.error(str(ex))
    else:
        exhaustive(rows)


if __name__=='__main__':
    main()
