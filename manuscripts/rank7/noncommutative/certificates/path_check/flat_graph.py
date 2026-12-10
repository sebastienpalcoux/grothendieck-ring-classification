"""Prepare the sparse local transfers for the direct depth-five path check."""
from collections import defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import lcm
from pathlib import Path
import json,sys


def build(jsonfile, outfile):
    data=json.loads(Path(jsonfile).read_text())
    assert data['basis']==['1','phi','i','phi*i']
    H=defaultdict(set);V=defaultdict(set);cells={}; scalars=[]
    for s,h,t,v,u,ui in data['cells']:
        H[s].add(h);V[s].add(v)
        ids=[]
        for row in [u,ui]:
            a=tuple(map(Fraction,row))
            if a not in scalars:scalars.append(a)
            ids.append(scalars.index(a))
        cells[s,h,t,v]=ids
    for g in (H,V):
        for s,vs in g.items():g[s]=tuple(sorted(vs))
    den=lcm(*(z.denominator for a in scalars for z in a))
    @lru_cache(None)
    def ways(s,steps):
        if not steps:return ((s,),)
        return tuple((s,)+p for v in (V if steps[0]=='V' else H)[s]
                     for p in ways(v,steps[1:]))
    result=open(outfile,'w')
    def put(*x):print(*x,file=result)
    put(den,len(scalars))
    for row in scalars:
        a,b,c,d=[int(x*den) for x in row]
        # Multiplication by a+b phi+i(c+d phi), ordered (1,phi,i,i phi).
        put(a,b,-c,-d, b,a+b,-d,-c-d,c,d,a,b,d,c+d,b,a+b)
    for root,depths in [(0,[2,3,4,5]),(7,[2,3,4,5])]:
        for ell in depths:
            put(root,ell)
            initial={}
            for p in ways(root,'H'*ell):initial.setdefault(p[-1],[]).append(p)
            seed=sorted(k for k,ps in initial.items() if len(ps)==1)
            if ell==5:
                old_ends={p[-1] for p in ways(root,'H'*(ell-2))}
                assert seed==sorted(set(initial)-old_ends)
                offset = 14 if root==0 else 21
                assert seed==[offset+j for j in (2,4,5,6)]
            put(len(seed),*seed)
            seen={root}; queue=deque([root]);order=[]
            while queue:
                x=queue.popleft();order.append(x)
                for v in V[x]:
                    if v not in seen:seen.add(v);queue.append(v)
            assert len(order)==14
            put(len(order))
            for s in order:
                put(s)
                ends={p[-1] for p in ways(s,'H'*ell+'V')}
                put(len(ends))
                for t in sorted(ends):
                    layers=[[p for p in ways(s,'H'*j+'V'+'H'*(ell-j)) if p[-1]==t]
                            for j in range(ell,-1,-1)]
                    assert len(set(map(len,layers)))==1
                    dim=len(layers[0]);put(t,dim)
                    for at,pths in [(0,layers[0]),(1,layers[-1])]:
                        groups=defaultdict(list)
                        for i,p in enumerate(pths):
                            groups[p[1] if at else p[-2]].append(i)
                        put(len(groups))
                        for k,ids in sorted(groups.items()):put(k,len(ids),*ids)
                    for j,(old,new) in zip(range(ell,0,-1),zip(layers,layers[1:])):
                        ind={p:i for i,p in enumerate(new)}
                        local=[]
                        for i,p in enumerate(old):
                            x,h,z=p[j-1:j+2]
                            for v in V[x]:
                                ks=cells.get((x,h,z,v))
                                if ks is None:continue
                                ii=ind[p[:j]+(v,)+p[j+1:]]
                                local.append((i,ii,*ks))
                        put(len(local))
                        for step in local:put(*step)
    result.close()

if __name__=='__main__': build(*sys.argv[1:])
