"""Forced modular matrices of the two rank-36 problems.

GP uses exact arithmetic in Q(zeta_120).  Check the two different
restriction matrices against the eight-object products in the tables.
"""
import json
from pathlib import Path
from subprocess import run as execute, DEVNULL, PIPE

DIR=Path(__file__).resolve().parents[1]
FILE=DIR/'A23-centralizer.json'


def labels():
    for name in 'ABCDEFGHIJK':
        for first in '+-':
            for second in ('+-' if name in 'AC' else ['']):
                for copy in ('12' if name in 'BDEGK' else ['']):
                    yield name+first+second+copy


def check_products(N,F,C):
    J=range(8)
    assert F[0]==[1]+[0]*7
    for i,X in enumerate(F):
        V=[[sum(X[a]*C[a][b][c] for a in J) for c in J] for b in J]
        for j,Y in enumerate(F):
            m=[sum(Y[b]*V[b][c] for b in J) for c in J]
            n=[sum(k*u for k,u in zip(N[i][j],col)) for col in zip(*F)]
            assert n==m


def data():
    proc=execute(['gp','-fq','-s','256M',str(Path(__file__).with_suffix('.gp'))],
                 stdin=DEVNULL,stdout=PIPE,stderr=PIPE,text=True,check=True)
    assert not proc.stderr,proc.stderr
    v=proc.stdout.splitlines()
    assert len(v)==8 and v[-1]=='rot36 ok'
    assert v[:3]==['dim 22','dim 25','dim 26']
    t,S,N,(FA,FB)=map(json.loads,v[3:-1])
    FB=[[row[k] for k in (0,1,4,5,2,3,6,7)] for row in FB]
    assert len(t)==len(S)==len(N)==len(FA)==len(FB)==len(list(labels()))==36
    assert max(max(max(row) for row in A) for A in N)==130
    assert sum(sum(sum(row) for row in A) for A in N)==1013994
    parts=json.loads((DIR/'rank8-rings.json').read_text())
    C={R['key']:R['N'] for R in parts['realized']+parts['unresolved']}
    check_products(N,FA,C['R15'])
    check_products(N,FB,C['R'])
    return dict(description="Common rank-36 modular data and both restrictions realized for Nos. 125 and 128 (formerly A2 and A3). "
        "z=exp(2*pi*i/120). Each matrix entry of S_times_120 gives coefficients "
        "in increasing powers 0 to 31 of z. Twists are powers of z. "
        "N[i][j][k] is the multiplicity of k in i times j. Restriction rows "
        "use the indicated bases, in the same order as rank8-rings.json.",
        labels=list(labels()),twists=t,S_times_120=S,N=N,
        basis_A2="1 X Y Z g gX gY gZ".split(),F_A2=FA,
        basis_A3="1 f g gf X fX gX gfX".split(),F_A3=FB)


def run():
    assert json.loads(FILE.read_text(encoding='utf8'))==data()
    print("Rank 36: common modular data, dimensions 22 25 26")
    print("Maximum 130, total 1013994, both restriction maps verified")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
