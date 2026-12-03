from verify_quadratic_73_77 import *
from itertools import combinations,product
from functools import cache
from collections import defaultdict
def large_frames(cap, prefix=(3,3,5), details=False):
    blocks=tuple(Counter(prefix).items())
    assert len(blocks)==2
    shell=defaultdict(list)
    parts=[]
    def visit(data,rows,stab):
        if len(data)==2:
            parts.append((data,rows,stab));return
        f,m=blocks[len(data)]
        pool={g for g in frame.groups(f,m) if all(frame.dot(r,q)==0 for q in g[1:] if q for r in rows)}
        while pool:
            g=min(pool);pool-={frame.move(g,p) for p in stab}
            visit(data+[g],rows+[q for q in g[1:] if q],tuple(p for p in stab if frame.move(g,p)==g))
    visit([],[],frame.perms)
    for selected,rows,stab in parts:
        # Retained 3-pair must be rational by a diagonal one (or a classified triangle).
        if prefix[:2]==(3,3) and selected[0][0]!=1:continue
        # Elementary longest-prefix two-dimensional slice for the unique fourth row.
        for piv in combinations(range(1,6),3):
            C=[[r[i] for i in piv] for r in rows]
            den=frame.det(C)
            if den:break
        free=tuple(i for i in range(1,6) if i not in piv)
        adj=[]
        for a in range(3):
            adj.append([((-1)**(a+b))*frame.det([z[:a]+z[a+1:] for i,z in enumerate(C) if i!=b]) for b in range(3)])
        delta=[[sum(-x*r[i] for x,r in zip(row,rows)) for i in (0,*free)] for row in adj]
        bound=isqrt(cap)
        for A,B in product(range(-bound,bound+1),repeat=2):
            rr=[z[0]+A*z[1]+B*z[2] for z in delta]
            if any(x%den for x in rr):continue
            u=[1,0,0,0,0,0]
            for j,x in zip(piv,rr):u[j]=x//den
            for j,x in zip(free,(A,B)):u[j]=x
            N=frame.dot(u,u)
            if N<=prefix[-1] or N>cap or min(u)>=0:continue
            if prefix[:2]==(3,3) and N%3:continue
            u=tuple(u)
            if any(tuple(u[i] for i in p)<u for p in stab):continue
            gs=tuple(selected+[(0,u,())])
            cand=frame.classify(tuple(f for f,m in blocks)+(N,),gs)
            if not cand:continue
            h,v,r=cand;Q=frame.dot(v,v);s=1-sum(F(1,f) for f in (*prefix,N))
            if s<F(1,15) or ((s*Q).numerator*r).denominator!=1:continue
            dims=tuple(sorted(int(x) for x,y in zip(h,v) if not y))
            if dims.count(1)==3:continue
            shell[N].append((Q,dims,r,gs,tuple(h),tuple(v)) if details else (Q,dims,r))
    return {N:set(z) for N,z in shell.items()}
def main():
 def go(prefix,left,mass):
  if not left:
   if F(13,15)<=mass<=F(14,15):yield prefix
   return
  assert mass<F(13,15)
  for f in range(prefix[-1] if prefix else 3,1+int(left/(F(13,15)-mass))):
   new=prefix+(f,)
   if new in [(3,3,3),(3,3,4),(3,3,5),(3,3,6)]:continue
   yield from go(new,left-1,mass+F(1,f))
 results=set()
 def do(tup,rows):
  s=1-sum(F(1,d) for d in tup)
  for Q,d,r in rows:
   for c in (57,60,61,65,69):
    if possible(s,Q,c,r):results.add((tup,Q,c,r))
 for tup in go((),4,F(0)):
  if tup[:2]==(3,3) and all(d%3 for d in tup[2:]):continue
  do(tup,line_rows(tup))
 for n,rows in sorted(large_frames(3658).items()):do((3,3,5,n),rows)
 expected={
 ((3,4,4,12),3,61,F(0)),((4,4,5,5),10,61,F(0)),
 *(( (3,4,4,17),22,c,F(a,121)) for c in (60,69) for a in (42,79)),
 *(( (3,4,4,25),38,57,F(a,361)) for a in (37,324)),
 *(( (3,3,5,1095),29,57,F(a,841)) for a in (96,745))}
 assert results==expected
 print("The five field tests leave just the explicit eleven field/frame residues." if len(results)==11 else f"{len(results)} field/frame residues.")

def small60():
    from pathlib import Path
    import json
    data=json.loads((Path(__file__).resolve().parents[1]/"rank6_atlas_crosswalk.json").read_text())
    for item in data["modeled"]+data["unresolved"]:
        N=item["N"]
        C=[[sum(m[i][k]*m[j][k] for m in N for k in range(6))
            for j in range(6)] for i in range(6)]
        C2=[[sum(C[i][k]*C[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
        for d in range(1,16):
            P=[[C2[i][j]-10*d*C[i][j]+10*d*d*(i==j)
                for j in range(6)] for i in range(6)]
            assert frame.det(P)!=0

def preliminaries():
 s=F(2,15)
 z=[]
 for c in (57,60,61,65,69):
  cap=int(2*(c*s*s+1)/(c*s*s-1))
  z.extend((c,t) for t in range(3,cap+1) if c*isqrt((t*t-4)//c)**2==t*t-4)
 assert z==[(57,302),(60,8),(60,62)] and all(c*s*s*(t-2)==t+2 for c,t in z if t!=8)
 h=F(133,1000)
 assert 1/(s-h)==3000 and (2*(57*h*h+1)/(57*h*h-1)+1)/h<3658
 for f in (17,25):
  mass=F(1,6)-F(1,f)
  pairs=[]
  for a in range(2,1+int(2/mass),2):
   if 1<=a*mass:
    if 1==a*mass:continue
    b=1/(mass-F(1,a))
    if b.denominator==1 and b.numerator%2==0:pairs.append((a,int(b)))
  assert pairs==([] if f==17 else [(8,600)])
 small60()

if __name__=='__main__':
 preliminaries()
 main()
