"""Two rank-26 possibilities, with three choices when marking induction."""
import json
from pathlib import Path
from subprocess import run as execute, DEVNULL, PIPE
from rotdata import check_products

DIR = Path(__file__).resolve().parents[1]
FILE = DIR/'Q24-center.json'
LABELS = ('P Pprime A B H0 H1 H2 H3 E1 E2 J1 J2 J3 K1 K2 K3 '
          'Y1 Y2 Y3 Y4 Z1 Z2 Z3 Z4 Z5 Z6').split()


def data():
    proc = execute(['gp','-fq','-s','256M',str(Path(__file__).with_suffix('.gp'))],
                   stdin=DEVNULL, stdout=PIPE, stderr=PIPE, text=True, check=True)
    assert not proc.stderr, proc.stderr
    lines = proc.stdout.splitlines()
    assert len(lines) == 11 and lines[-1] == 'q26 ok'
    t = json.loads(lines[0])
    parts = json.loads((DIR/'rank8-rings.json').read_text())
    rules = {R['key']:R['N'] for R in parts['realized']+parts['unresolved']}
    options = []
    for i, name in enumerate(('L0','H2-H3','E1-E2')):
        S,N,(F,G) = map(json.loads,lines[3*i+1:3*i+4])
        assert len(S)==len(N)==len(F)==len(G)==len(t)==len(LABELS)==26
        check_products(N,F,rules['thirteen10R'])
        check_products(N,G,rules['thirteen16R'])
        # Vafa relation, with four incoming labels.
        dual = [next(j for j in range(26) if N[l][j][0]) for l in range(26)]
        from itertools import combinations_with_replacement
        def phase(i,j,k,l):
            return sum(n*m*b for n,m,b in zip(N[i][j],N[dual[k]][dual[l]],t))
        for i,j,k,l in combinations_with_replacement(range(26),4):
            rank = sum(n*m for n,m in zip(N[i][j],N[dual[k]][dual[l]]))
            assert (phase(i,j,k,l)+phase(i,k,j,l)+phase(i,l,j,k)
                    -rank*(t[i]+t[j]+t[k]+t[l]))%156 == 0
        options.append(dict(choice=name,S_times_468=S,N=N,F_Q2=F,F_Q4=G))
    return dict(description="Three markings considered at discriminant 13. L0 occurs for the two constructions. The other datum remains a formal possibility. "
        "z=exp(2*pi*i/156). Entries of 468 S are coefficients in ascending "
        "powers 0 to 47 of z. Twists are powers of z. N[i][j][k] is the "
        "multiplicity of k in i times j. The restriction matrices have columns "
        "in the orders of Q2 and Q4 in rank8-rings.json. Here the two maps are displayed independently with the same first eight labels. See rank26.json for their simultaneous marking.",
        labels=LABELS,twists=t,options=options)


def realized(d):
    """The two induction labels in a single ordering of the same center."""
    L=d['options'][0]
    assert L['choice']=='L0'
    # Q4 h,x1,x2,x3 are H0,H1,H2,H3.
    # Q2 h,x1,x2,x3 are H2,H0,E1,E2.
    order=[0,1,2,3,5,8,4,9,6,7]+list(range(10,26))
    left=L['F_Q4']
    right=[L['F_Q2'][i] for i in order]
    J=[j for j,r in enumerate(right) if r[0]]
    K=[j for j,r in enumerate(left) if r[0]]
    assert J==[0,1,2,3,4,6,8,9] and K==list(range(8))
    rules={a['key']:a['N'] for a in json.loads((DIR/'rank8-rings.json').read_text())['realized']}
    check_products(L['N'],right,rules['thirteen10R'])
    check_products(L['N'],left,rules['thirteen16R'])
    cross=[[sum(x[i]*y[j] for x,y in zip(left,right)) for j in range(8)] for i in range(8)]
    assert [row[0] for row in cross]==[6,8,11,8,6,36,39,40]
    assert cross[0]==[6,18,25,22,22,20,33,36]
    # Ring automorphisms may exchange X2 and X3 of Q4.  In Q2 the two equal underlying columns
    # may be interchanged independently.
    w4=[1,1,1,1,0,1,2,1]
    w2=[1,1,2,1,1,0,1,1]
    def vals(w,M):
        return [sum(a*b for a,b in zip(w,r)) for r in M]
    assert vals(w4,left)==vals(w2,right)
    dual=[next(j for j in range(26) if L['N'][i][j][0]) for i in range(26)]
    return dict(description="Common Drinfeld center of Q2 and Q4 constructed in Sections 208 and 209. "
        "Theorem 210.1 identifies L0. Indices start at zero. z=exp(2*pi*i/156). "
        "The coefficients of 468 times the normalized S-matrix use the ascending "
        "power basis 1,z,...,z^47. The twists are z^twists[i]. N[i][j][k] is the "
        "multiplicity of k in i times j. Restriction columns have basis orders "
        "from rank8-rings.json, up to the permutations of equal dimensions explained "
        "in Section 210. The two arrays of induction labels specify the underlying "
        "objects of the Lagrangian algebras. They do not encode multiplication morphisms.",
        rank=26,exponent=156,unit=0,choice="L0",labels=LABELS,dual=dual,
        twists=d['twists'],S_times_468=L['S_times_468'],N=L['N'],
        induction_Q2=J,induction_Q4=K,F_Q2=right,F_Q4=left)


def export():
    d=data()
    FILE.write_text(json.dumps(d,separators=(',',':'))+'\n',encoding='utf8')
    (DIR/'rank26.json').write_text(json.dumps(realized(d),separators=(',',':'))+'\n',encoding='utf8')


def run():
    d = data()
    assert json.loads(FILE.read_text(encoding='utf8')) == d
    assert json.loads((DIR/'rank26.json').read_text(encoding='utf8'))==realized(d)
    print("Rank 26: modular relations, second indicators, Vafa and both restrictions")
    for item in d['options']:
        N = item['N']
        print(" ",item['choice'],max(max(max(row) for row in X) for X in N),
              sum(sum(sum(row) for row in X) for X in N))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
