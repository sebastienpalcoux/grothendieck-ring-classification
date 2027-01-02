"""Compare all 22 lower integral records against their source tables."""
from common import HERE
from pathlib import Path
import json
data={}
for n in [5,6]:
    for r in json.load(open(HERE.parent/'inputs'/('rank%d.json'%n))):
        P=r['simple_dimension_polynomials']
        if not all(len(x)==n-4 for x in P):continue
        name=str(n)+'.'+str(r['row'] if n==5 else r['id'])
        d=[x[0] if n==5 else -x[1] for x in P]
        data[name]=[d,r['N']]
assert len(data)==22
assert data==json.loads((HERE/'lower.json').read_text())
print('Confirmed 22 integral records from ranks five and six.')
