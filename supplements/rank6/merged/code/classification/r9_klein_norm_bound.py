"""Field-degree and algebraic-integer height bound for the Klein R'(4) solution."""
from collections import Counter
from fractions import Fraction
from functools import reduce
from pathlib import Path
import gzip, json, sys
from r9_klein_radical_field import Field, sc
here=Path(__file__).resolve().parent

def norm_bound(edges):
    record=json.loads((here/'r9_klein_radical_candidate.json').read_text())
    roots=record['radicands']
    assert len(roots)==185 and len(record['coefficients'])==281
    field=Field()
    for a,b,c,d,v in roots[1:]:
        assert v>0 and 144%v==0
        assert Fraction(abs(a)+2*abs(b)+2*abs(c)+3*abs(d),v)<=Fraction(41,2)
        field.root(sc((a,b,c,d),Fraction(1,v)))
    # Principal real and imaginary parts of zeta_16.
    for k in (1,-1):field.root(sc((2,k,0,0),Fraction(1,4)))
    assert len(field.prod)==4
    for records in edges.values():
        assert max(Counter(w[0] for w in records).values())<=2
        assert all(0<=j<282 and 0<=phase<16 and 0<=power<=2 for _,j,phase,power in records)
    # 12 times a radical or its imaginary multiple is an algebraic integer.
    # 2 clears each edge coefficient; hence 24 clears every full edge entry.
    limit=24**3*(68**2*20**3+68*20**2)
    assert limit<2**40
    assert 24**3*limit**31<2**1300
    return 1300
if __name__=='__main__':
    source=Path(sys.argv[1]) if len(sys.argv)>1 else here/'r9_klein_edges.json.gz'
    with gzip.open(source,'rt',encoding='ascii') as fp:
        n=norm_bound(json.load(fp))
    print('A nonzero residual has absolute value greater than 2^(-%d).'%n)
