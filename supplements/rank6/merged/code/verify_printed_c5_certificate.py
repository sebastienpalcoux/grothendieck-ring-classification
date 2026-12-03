"""Independent comparison of printed TeX orbit representatives with verifier input.

This audit reads, but does not execute or modify, the construction scripts.
It also independently checks the displayed CRT constants and scalar algebra.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import argparse, ast, json, re, sys
import sympy as sp

if not __debug__:
    raise SystemExit('Run with assertions enabled, without -O or -OO.')
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--tex', type=Path, required=True, help='The single merged rank6.tex source.')
parser.add_argument('--output', type=Path, required=True, help='Destination JSON certificate.')
args=parser.parse_args()
SOURCE=args.tex
CODE=Path(__file__).resolve().parent/'c5_40/exact_construction'
tex=SOURCE.read_text()
tree=ast.parse((CODE/'exact_izumi_orbits.py').read_text())
assign=next(node for node in tree.body if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='REPRESENTATIVES' for t in node.targets))
reps=ast.literal_eval(assign.value)
scope=tex.split(r'\subsection{Complete orbit tables for the exact tensor}',1)[1].split(r'\section{An exact finite verification criterion}',1)[0]
tables=re.findall(r'\\begin\{tabular\}.*?\\end\{tabular\}',scope,re.S)
assert len(tables)==2

def value_id(value,kind):
    pattern=r'\\mathfrak '+('a' if kind=='A' else 'm')+r'_\{(\d+),(\d+)\}'
    m=re.fullmatch(pattern,value)
    if m:return 1+12*int(m[1])+int(m[2])
    assert kind=='A'
    return {r'\eta_0':49,r'\eta_1':50,r'-\eta_1':51,r'\eta_+':52,r'\eta_-':53}[value]

printed={name:{} for name in reps}
for key,value in re.findall(r'\$(\d{4})\$\s*&\s*\$([^$]+)\$',tables[0]):
    k=tuple(map(int,key));assert k not in printed['A']
    printed['A'][k]=value_id(value,'A')
for line in tables[1].splitlines():
    entries=re.findall(r'\$(\d{4})\$\s*&\s*\$([^$]+)\$',line)
    if not entries:continue
    assert len(entries)==2
    for name,(key,value) in zip(('S1','S5'),entries):
        k=tuple(map(int,key));assert k not in printed[name]
        printed[name][k]=value_id(value,name)
for name,entries in reps.items():
    assert printed[name]=={tuple(k):v for k,v in entries},name

# Independently recompute the support and the number of possible external
# cubic equations, without using the verifier's vectorized index code.
charges=[(1,0),(2,0),(0,1),(0,2),(2,2),(1,1),(1,2),(2,1)]
def add(*items):return tuple(sum(item[k] for item in items)%3 for k in (0,1))
pair={a:0 for a in product(range(3),repeat=2)}
triple=pair.copy()
for a,b in product(charges,repeat=2):pair[add(a,b)]+=1
for a,b,c in product(charges,repeat=3):triple[add(a,b,c)]+=1
assert pair[(0,0)]==8 and set(v for k,v in pair.items() if k!=(0,0))=={7}
assert sum(v*v for v in pair.values())==456
assert triple[(0,0)]==56 and set(v for k,v in triple.items() if k!=(0,0))=={57}
assert sum(v*v for v in triple.values())==29128

data=json.loads((CODE/'exact_izumi_tensor.json').read_text())
vals=[[F(a) for a in row] for row in data['values']]
weights=[3**(j&1)*2**((j>>1)&1)*4**((j>>4)&1) for j in range(64)]
den=sp.ilcm(*(a.denominator for row in vals for a in row))
Nb=max(sum(abs(a)*w for a,w in zip(row,weights)) for row in vals)
T=57600*int(den)**3
H=T*(40*F(9,4)*Nb**3+3*Nb**2+F(63,10))
primes=[4192561,4192021,4190161]
P=sp.prod(primes)
assert den==480 and Nb==F(303,8)
assert T==6370099200000 and H==31176634951618560000
assert P==73643352360627070741 and P>2*H
assert all(sp.isprime(p) for p in primes)

# Exact algebra checks on the intended positive embedding.  These are
# separate from the large full-equation replay already done by the parent.
r=sp.sqrt(5);s=sp.sqrt(3);t=sp.sqrt(10+2*r)
h=sp.sqrt((r-2)/15);xx2=(-120+60*r+s*(3*r-5)*t)/480
phi=(1+r)/2
assert sp.simplify((phi**2*r*s*h)**2-phi)==0
assert sp.simplify((20+9*r)**2-(5+40*(20+9*r)))==0
assert sp.simplify(1/((20+9*r)*r)-(9-4*r)/5)==0
assert sp.simplify(1/(20+9*r)-(-20+9*r)/5)==0
# Both terms in the numerator of xx2 are strictly positive because
# sqrt(5)>2 and 3sqrt(5)>5.  Thus all five prescribed real roots exist.
assert sp.ask(sp.Q.positive(xx2))

out=dict(passed=True,printed_representatives={k:len(v) for k,v in printed.items()},
         supported_quadruples=456,supported_external_cubic_indices=29128,
         checked_cubic_indices_per_evaluation=25*29128,total_cubic_indices=25*8**6,
         coefficient_denominator=int(den),weighted_norm=str(Nb),clearing_multiplier=T,
         coefficient_height_bound=int(H),prime_product=int(P),all_three_primes_prime=True,
         scope='Printed representatives equal exact-code representatives; support counts, scalar identities, exact norms and displayed CRT bounds independently checked. Full cubic replay is a separate parent gate.')
path=args.output
path.parent.mkdir(parents=True, exist_ok=True)
path.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
