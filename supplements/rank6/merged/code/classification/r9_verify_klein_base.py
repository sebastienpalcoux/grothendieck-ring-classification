"""Verify the Ising-semion coefficient category on all its simple tensors."""
from itertools import product
from r9_klein_exact_trees import T, Id, assoc, braid, ten
from r9_klein_cyclotomic import ZERO

def agree(f,g):
    assert f.x==g.x and f.y==g.y
    for label in f.m.keys()|g.m.keys():
        lhs=f.m[label].entries if label in f.m else {}
        rhs=g.m[label].entries if label in g.m else {}
        assert lhs==rhs

simples=tuple(product(range(3),range(2)))
for a,b,c in product(simples,repeat=3):
    abc=assoc(a,b,c)
    agree(abc.adj()@abc,Id(T(T(a,b),c)))
    left=assoc(b,c,a).adj()@ten(Id(b),braid(a,c))@assoc(b,a,c)@ten(braid(a,b),Id(c))@abc.adj()
    right=assoc(c,a,b)@ten(braid(a,c),Id(b))@assoc(a,c,b).adj()@ten(Id(a),braid(b,c))@abc
    agree(braid(a,T(b,c)),left)
    agree(braid(T(a,b),c),right)
for a,b,c,d in product(simples,repeat=4):
    lhs=ten(Id(a),assoc(b,c,d))@assoc(a,T(b,c),d)@ten(assoc(a,b,c),Id(d))
    rhs=assoc(a,b,T(c,d))@assoc(T(a,b),c,d)
    agree(lhs,rhs)
print("Verified all 1296 coefficient-category pentagons and both hexagons on all triples.")
