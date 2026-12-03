"""Exact feasibility of the first vacuum-cap moment constraints.

All equalities are in Q(zeta_30). This verifies a necessary subsystem and
makes no claim that the candidate fusion rules are categorifiable.
"""
from pathlib import Path
from runpy import run_path
here = Path(__file__).resolve().parent
candidates = (here, here / 'classification', here.parent / 'classification',
              here.parent / 'round10' / 'classification')
source = next(folder / 'verify_near_three_channels.py' for folder in candidates
              if (folder / 'verify_near_three_channels.py').is_file())
s=run_path(str(source))
N,D,K=s['fusion'],s['dimension'],s['field']
U=4;d=s['d'];exps=s['all_exponents'];channels=s['channels'];overlaps=s['overlaps']
count=0
for P,r in s['channel_exponent'].items():
 if P==0:continue
 weights=[]
 for Y,blocks in channels.items():
  if not N[P][U][Y]:continue
  total=sum(mult for mult,labels in blocks if r in labels)
  assert total>0
  assert total == (6 if P>=6 and Y!=P else 1)*N[P][U][Y]
  target=K(N[P][U][Y])*D[Y]/(D[P]*d)
  row=[]
  for mult,labels in blocks:
   if r not in labels:continue
   weight=target*K(mult)/K(total)
   assert s['positive'](weight)
   row.append(weight)
   weights.append((Y,labels,weight))
  assert sum(row)==target
 for e in exps:
  value=sum(weight*overlaps(labels,-1 if Y==1 else 1)[r,e]
            for Y,labels,weight in weights)
  assert value==s['pair_dim'][e]/(d*d)
  count+=1
 # In the known total-U four-point block, a cubic label occupies 1/6
 # of its repeated eigenvalue space. An edge label occupies all of it.
 known=sum(w for Y,ls,w in weights if Y==U and len(ls)==5)
 assert known==K(1)/(D[P]*K(6 if P>=6 else 1))
 assert sum(w for Y,ls,w in weights)==K.one
print(f'Checked {count} exact cap spectral moments and the known four-point weights.')
print('Every cap moment system admits strictly positive uniform block weights.')
print('This necessary scalar subsystem does not assert a compatible B4 or pentagon solution.')
