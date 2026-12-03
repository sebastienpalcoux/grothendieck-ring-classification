"""Check the finite squareclass branches after two codegree-four rows."""
from fractions import Fraction as F
from itertools import combinations,product
from math import isqrt
from verify_quadratic_17 import squarefree_part
from verify_quadratic_33_short import frame,possible
from verify_quadratic_unit_orbits import admissible_parities


def candidates(prefix):
    from collections import Counter
    blocks=Counter(prefix)
    def visit(groups,rows,stabilizer):
        if len(groups)==len(blocks):
            yield groups,rows,stabilizer
            return
        f=tuple(blocks)[len(groups)]
        pool={g for g in frame.groups(f,blocks[f])
              if all(frame.dot(a,r)==0 for a in g[1:] if a for r in rows)}
        while pool:
            g=min(pool)
            pool-={frame.move(g,p) for p in stabilizer}
            fixed=[p for p in stabilizer if frame.move(g,p)==g]
            yield from visit(groups+(g,),rows+tuple(a for a in g[1:] if a),fixed)
    yield from visit((),(),frame.perms)


def prefix_frames(prefix,cap,classes,details=False):
    targets={m*i*i for m in classes for i in range(1,isqrt(cap//m)+1) if m*i*i>prefix[-1]}
    blocks=tuple(dict.fromkeys(prefix))
    saved={}
    for groups,rows,stabilizer in candidates(prefix):
        for piv in combinations(range(1,6),3):
            C=[[r[i] for i in piv] for r in rows]
            den=frame.det(C)
            if den:
                break
        free=[i for i in range(1,6) if i not in piv]
        adj=[[(-1)**(k+l)*frame.det([z[:k]+z[k+1:] for i,z in enumerate(C) if i!=l])
              for l in range(3)] for k in range(3)]
        coefs=[[sum(-x*r[i] for x,r in zip(w,rows)) for i in (0,*free)] for w in adj]
        radius=isqrt(cap)
        for x,y in product(range(-radius,radius+1),repeat=2):
            values=[u[0]+x*u[1]+y*u[2] for u in coefs]
            if any(z%den for z in values):
                continue
            row=[1,0,0,0,0,0]
            for i,z in zip(piv,values):
                row[i]=z//den
            for i,z in zip(free,(x,y)):
                row[i]=z
            N=frame.dot(row,row)
            if N not in targets or min(row)>=0:
                continue
            row=tuple(row)
            if any(tuple(row[i] for i in p)<row for p in stabilizer):
                continue
            answer=frame.classify(tuple(blocks)+(N,),groups+((0,row,()),))
            if answer is None:
                continue
            h,v,r=answer
            if sum(a==1 and not q for a,q in zip(h,v))==3:
                continue
            Q=frame.dot(v,v)
            s=1-sum(F(1,f) for f in prefix)-F(1,N)
            if s<F(1,15) or (s-F(2,3500))**2>F(1,5):
                continue
            if possible(s,Q,5,r):
                if details:
                    data=(groups+((0,row,()),),h,v)
                    saved.setdefault((N,Q,r),[]).append(data)
                else:
                    saved[N,Q,r]=(s,h,v)
    return saved


def row_frames(b,cap):
    return prefix_frames((4,4,b),cap,(squarefree_part(b),squarefree_part(5*b)))


def sqrt_upper(x):
    scale=10**7
    return F(1+isqrt(int(x*scale**2)),scale)


def run():
    from verify_golden_four_profiles import signs
    results=set()
    for b,maximum,cut in ((5,1,60),(9,1,27),(10,6,557),(18,10,199)):
        s=F(1,2)-F(1,b)-F(1,cut)
        D=max(F(3500),cut**2*(s-F(1,3500)))
        lower=(1-2/(s*D))*(s+4-F(4*maximum,b)-4*sqrt_upper(F(6,cut)))-8*sqrt_upper(6/D)
        upper=sqrt_upper(F(5))*(1-2*(s-2/D)**2)
        assert lower>upper
        for (N,Q,r),(s,h,v) in row_frames(b,cut).items():
            if admissible_parities(s,Q,r,3):
                results.add((b,N,Q,r))
    assert results=={(5,36,49,r) for r in (F(41,2401),F(2360,2401))}
    p=(4,4,5,36)
    s=1-sum(F(1,n) for n in p)
    fs=sorted(set(p),key=lambda f:len(frame.groups(f,p.count(f))))
    reached=set()
    for gs,(h,v,r) in frame.search(p)[1]:
        Q=frame.dot(v,v)
        if not possible(s,Q,5,r) or not admissible_parities(s,Q,r,3):
            continue
        for nu in signs(gs,fs,h,v,Q,r,s):
            H,V=frame.dot(h,nu),frame.dot(v,nu)
            reached.add((H,V))
            lower=(s-F(2,3500))*abs(1+4*H)-8*abs(V)*sqrt_upper(F(1,3500*Q))
            assert lower>sqrt_upper(F(5))*(1-2*(s-F(2,3500))**2)
    assert len(reached)==4
    assert not row_frames(11,6500)
    assert not any(admissible_parities(s,Q,r,3)
                   for (N,Q,r),(s,h,v) in row_frames(19,6500).items())
    print('Five golden short-four prefixes close through the bounded endpoints; all moment bounds verified.')


if __name__=='__main__':
    run()
