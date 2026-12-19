"""Verify the construction independently of the classification search.

GP constructs Q4 from the cells alone, then the other even category
and a coseparable coalgebra in it.  The last calculation here checks
the restriction matrix of its bicomodules.
"""
from ast import literal_eval
from pathlib import Path
from subprocess import run as execute, DEVNULL, PIPE
from thirteenrows import candidates


def run():
    proc=execute(['gp','-fq','-s','768M',str(Path(__file__).with_suffix('.gp')),
                  str(Path(__file__).with_name('q4tube.gp')),
                  str(Path(__file__).with_name('q2.gp'))],
                 stdin=DEVNULL, stdout=PIPE, stderr=PIPE, text=True, check=True)
    assert not proc.stderr,proc.stderr
    lines=proc.stdout.splitlines()
    assert len(lines)==10 and lines[2]=='Q4 ok'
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
    print('Q2: other even category, 20 cyclic decompositions, coalgebra identities')
    print('Nonzero commutator and restriction matrix verified.')
    print('Rank 26: tube algebra gives L0 and six common induction summands.')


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


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
