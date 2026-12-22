"""Verify the construction independently of the classification search.

GP constructs Q4 from the cells alone, then the other even category
and the two coalgebras on 1+U8 and 1+U7.  We check the Gram matrices
for both categories of bimodules.
"""
from ast import literal_eval
from pathlib import Path
from subprocess import run as execute, DEVNULL, PIPE
from thirteenrows import candidates


def run():
    proc=execute(['gp','-fq','-s','768M',str(Path(__file__).with_suffix('.gp')),
                  str(Path(__file__).with_name('q4tube.gp')),
                  str(Path(__file__).with_name('q2.gp')),
                  str(Path(__file__).with_name('q17.gp'))],
                 stdin=DEVNULL, stdout=PIPE, stderr=PIPE, text=True, check=True)
    assert not proc.stderr,proc.stderr
    lines=proc.stdout.splitlines()
    assert len(lines)==11 and lines[2]=='Q4 ok'
    assert lines.pop()==("Q17: fixed 6, system 361 by 22 rank 18, "
                         "minors 225 by 10 rank 6, four commuting matrices")
    assert lines.pop(3)=='Rank 26, omega block: 146730 [143693, 823818, 830144] [5, -4, -4]'
    assert lines.pop(7)=='Marked induction: rank six, both rectangular factorizations'
    sizes=literal_eval(lines[0])
    assert sizes==[16,71,69,69,82,346,359,412,39,173,209,209,39,463,463,173]
    R=literal_eval(lines[1])
    T=dict(candidates())["thirteen16R"]
    assert R==[[list(v) for v in a] for a in T]
    print("Q4: duality, unitarity and 16 cyclic decompositions over Q(z)")
    print("Fiber totals",sizes)
    print("All 512 even coefficients agree with character inversion.")

    assert lines[5:]==["Coassociativity on both root lines",
                       "Nonzero commutator on the path 0,8,4,3","Q2 ok"]
    assert literal_eval(lines[3])==[20,20,91,91,91,91,456,456,281,281,281,281,
                                      39,173,209,209,39,463,463,173]
    gram(literal_eval(lines[4]))
    gram7(literal_eval(lines[4]))
    print('Q2: other even category, 20 cyclic decompositions, coalgebra identities')
    print('Q2 commutator, Q17 commuting matrices and four eigenlines, both restriction Gram matrices checked.')
    print('Rank 26: tube algebra gives L0, Q2 and Q4 share six induction summands.')


def gram(R):
    """The regular free-bicomodule Gram matrix. Use only integer arithmetic."""
    unit=[int(i==0 or i==8) for i in range(12)]
    G=[[sum((int(i==k)+R[8][i][k])*(int(k==j)+R[k][8][j])
            for k in range(12)) for j in range(12)] for i in range(12)]
    assert G[0][0]==2 and G[0][1]==0 and G[1][1]==1
    cols=[unit,[x-y for x,y in zip(G[0],unit)],G[1]]
    H=[[G[i][j]-sum(v[i]*v[j] for v in cols) for j in range(12)] for i in range(12)]
    assert [[H[i][j] for j in (2,3,6)] for i in (2,3,6)]==[
           [5,3,23],[3,5,18],[23,18,113]]
    def col(a,b,c):
        return [0,0,a,b,b,a,c,2*c-4*a-b,2*a+b,c-a-b,c-2*a,c-2*a]
    assert [col(a,b,c) for a,b,c in zip(H[2],H[3],H[6])]==H
    # The dimensions at 0,...,11 in the other even category.
    dims=[(1,0)]*2+[(3,1)]*4+[(18,5)]*2+[(11,3)]*4
    def dimension(v):
        A,B=[sum(t*d for t,d in zip(v,row)) for row in zip(*dims)]
        # Divide by 12+3*sqrt(13), of norm 27.
        a,b=12*A-39*B,12*B-3*A
        assert a%27==0 and b%27==0
        return a//27,b//27
    assert [dimension(v) for v in cols]==[(1,0),(11,3),(12,3)]
    for patt in [(6,6,4,4,3),(7,4,4,4,4)]:
        F=[col(1,b,c) for b,c in zip([2,1,0,0,0],patt)]
        assert [[sum(v[i]*v[j] for v in F) for j in range(12)] for i in range(12)]==H
        assert [dimension(v) for v in F]==(
          [(17,5),(18,5),(11,3),(11,3),(7,2)] if patt[0]==6 else
          [(21,6),(10,3),(11,3),(11,3),(11,3)])


def gram7(R):
    I=range(12)
    unit=[int(i in (0,7)) for i in I]
    other=[1,0,2,2,2,2,10,11,6,6,6,6]
    G=[[sum(((i==k)+R[7][i][k])*((j==k)+R[k][7][j]) for k in I)
        for j in I] for i in I]
    assert G[0]==[x+y for x,y in zip(unit,other)]
    K=((2,2,0),(2,9,3),(0,3,5))
    # coefficients of the remaining rows on a,b,w with c=a+5b+w
    M=[(0,0,0),(1,0,0)]+[(0,1,0)]*4+[(1,5,1),(0,5,1)]+[(0,3,1)]*4
    for i in I:
        for j in I:
            assert G[i][j]==unit[i]*unit[j]+other[i]*other[j]+sum(
                M[i][a]*K[a][b]*M[j][b] for a in range(3) for b in range(3))
    # Verify the dimensions of the five columns on the extended basis.
    A=[1,1]+[3]*4+[18]*2+[11]*4
    B=[0,0]+[1]*4+[5]*2+[3]*4
    for v,(m,n) in zip([unit,other,*zip(*M)],[(2,0),(36,10),(2,0),(17,5),(5,1)]):
        assert 2*sum(x*y for x,y in zip(v,A))==19*m+65*n
        assert 2*sum(x*y for x,y in zip(v,B))==19*n+5*m


def alternatives():
    """Repeat the three independent variations in the verification guide."""
    from tempfile import TemporaryDirectory

    def changed(source, replacements):
        for old, new in replacements:
            assert source.count(old) == 1, old
            source = source.replace(old, new)
        return source

    q4 = Path(__file__).with_suffix(".gp").read_text(encoding="utf8")
    tube = Path(__file__).with_name("q4tube.gp").read_text(encoding="utf8")
    tensor = [[list(v) for v in a] for a in dict(candidates())["thirteen16R"]]

    def check(source, center=None):
        with TemporaryDirectory() as temp:
            files = []
            for name, data in (("q4.gp", source), ("tube.gp", center)):
                if data is not None:
                    path = Path(temp) / name
                    path.write_text(data, encoding="utf8")
                    files.append(str(path))
            p = execute(["gp", "-fq", "-s", "768M", *files], stdin=DEVNULL,
                        stdout=PIPE, stderr=PIPE, text=True, check=True)
        assert not p.stderr, p.stderr
        rows = p.stdout.splitlines()
        assert len(rows) == (4 if center else 3) and rows[2] == "Q4 ok"
        assert literal_eval(rows[0]) == [16,71,69,69,82,346,359,412,39,173,209,209,39,463,463,173]
        assert literal_eval(rows[1]) == tensor
        if center:
            assert rows[3] == "Rank 26, omega block: 416193 [287576, 334119, 603031] [5, -4, -4]"

    check(changed(q4, [("1000037", "1000039"), ("468380", "200439")]))
    print("All 512 products agree with the second choice of prime and root.", flush=True)
    check(changed(q4, [("h=out[x][k];", "h=out[x][#out[x]+1-k];")]))
    print("All 512 products agree in reverse arrow order.", flush=True)
    check(q4, changed(tube, [("1000039", "1000081"), ("57980", "372246"),
                            ("146730", "416193"), ("143693,823818,830144", "287576,334119,603031")]))
    print("The rank-26 block of 9S agrees under the second reduction.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alternatives", action="store_true", help=alternatives.__doc__)
    if parser.parse_args().alternatives:
        alternatives()
    else:
        run()
