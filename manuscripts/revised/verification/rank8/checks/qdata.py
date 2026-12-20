"""Exact modular data forced in the rank-twenty problem.
The GP file works in the cyclotomic field. The reductions below are only
for the independence of two systems of powers of T.
"""
import json
from pathlib import Path
from subprocess import run as execute, DEVNULL, PIPE
from itertools import permutations

FILE = Path(__file__).resolve().parents[1]/'A1-centralizer.json'
LABELS='1 A B C W H0 H2 H1 H3 p m n O1 O2 z Z1 Z2 E1 E2 R'.split()


def minor(J,U):
    from math import prod
    n=len(J)
    assert len(U)==n
    def signs(p):
        return prod(1 if i<j else -1 for a,i in enumerate(p) for j in p[a+1:])
    return sum(signs(p)*pow(4,sum(j*U[k] for j,k in zip(J,p)),97)
               for p in permutations(range(n)))%97


def data():
    proc=execute(['gp','-fq','-s','64M',str(Path(__file__).with_suffix('.gp'))],
                 stdin=DEVNULL, stdout=PIPE, stderr=PIPE, text=True, check=True)
    assert not proc.stderr,proc.stderr
    lines=proc.stdout.splitlines()
    assert len(lines)==4 and lines[3]=='q20 ok'
    t,s,N=map(json.loads,lines[:3])
    assert len(t)==len(s)==len(N)==len(LABELS)
    assert max(max(max(row) for row in A) for A in N)==18
    assert sum(sum(sum(row) for row in A) for A in N)==26924
    return dict(description="Rank-twenty data realized by the quaternion construction (No. 94, formerly A1). "
        "z=exp(2*pi*i/96). S is given by the coefficients of 24 S "
        "in increasing powers 0 to 31 of z. Twists are powers of z. "
        "N[i][j][k] is the multiplicity of k in i times j.",
        labels=LABELS, twists=t, S_times_24=s, N=N)


def run():
    assert pow(4,24,97)==1 not in (pow(4,8,97),pow(4,12,97))
    assert minor([15,17,9],[0,1,5])==16
    assert minor([15,11,3,20,12],[0,1,5,7,11])==85
    assert json.loads(FILE.read_text(encoding='utf8'))==data()
    print("Quaternion centralizer: minors 16 85, S and T, second indicators")
    print("Rank 20, self-dual, maximum 18, total 26924")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
