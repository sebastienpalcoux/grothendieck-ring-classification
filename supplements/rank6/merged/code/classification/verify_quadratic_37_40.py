"""All-height character frames at discriminants 37 and 40."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from verify_quadratic_73_77 import frame, line_rows, possible
from verify_quadratic_57_69 import large_frames

def profiles(prefix=(), left=4, mass=F(0)):
    if not left:
        if F(5,6)<mass<=F(14,15):
            yield prefix
        return
    assert mass<F(5,6)
    for f in range(prefix[-1] if prefix else 3,1+int(left/(F(5,6)-mass))):
        new=prefix+(f,)
        if new not in ((3,3,3),(3,3,4),(3,3,5),(3,3,6),(3,4,4)):
            yield from profiles(new,left-1,mass+F(1,f))

def coefficients(gs,h,v,s,L):
    Q=frame.dot(v,v)
    for i,j,k in product(range(6),repeat=3):
        out=s*h[i]*h[j]*h[k]+(h[i]*v[j]*v[k]+v[i]*h[j]*v[k]+v[i]*v[j]*h[k]+L*v[i]*v[j]*v[k])/Q
        for f,(delta,a,b) in zip((3,4,444),gs):
            n=a[i]*a[j]*a[k]
            if delta:
                n+=delta*b[i]*b[j]*a[k]+abs(delta)*(a[i]*b[j]*b[k]+b[i]*a[j]*b[k])
            out+=F(n,4*f if delta else f)
        yield out

def run():
    slim=F(149,900)
    for c,t0 in [(37,146),(40,38)]:
        assert c*(t0-2)==36*(t0+2)
        bound=int(2*(c*slim**2+1)/(c*slim**2-1))
        assert [t for t in range(3,bound+1) if c*isqrt((t*t-4)//c)**2==t*t-4]==[t0]
        assert (1+t0)/slim<900
    result=set()
    data=list(profiles())
    assert len(data)==105
    for p in data:
        if p[:2]==(3,3) and p[2]%3:
            continue
        s=1-sum(F(1,f) for f in p)
        for Q,dims,r in line_rows(p):
            for c in (37,40):
                if possible(s,Q,c,r):
                    assert dims==(1,1,1,1)
                    result.add((c,p,Q))
    assert result=={(c,(4,4,4,9),5) for c in (37,40)}
    lines=set()
    eq444=[]
    eq120=[]
    for N,rows in large_frames(900,(3,4,4),True).items():
        s=F(1,6)-F(1,N)
        for Q,dims,r,gs,h,v in rows:
            for c in (37,40):
                if not possible(s,Q,c,r):continue
                lines.add((c,N,Q))
                if N%2:
                    assert dims==(1,1,2)
                    g=next(i for i in range(1,6) if not v[i] and h[i]==1)
                    assert gs[0][1][g]==gs[2][1][g]==1 and gs[1][1][g]==-2 and gs[1][2][g]==0
                    assert F(36,37)/8>F(1,37) and 2*F(36,37)*s*s>F(1,37)
                if N in (120,444):
                    k=2 if N==120 else 4
                    assert int((4/(s*Q))/(c-1/s**2))==k*k
                    assert [j for j in range(1,k+1) if (j/s)**2+4/(s*Q)==c*j*j]==[k]
                    step=s*Q
                    assert (k/step)%1==r
                    real=[a+k*b/(2*s) for a,b in zip(h,v)]
                    assert all(z.denominator==1 for z in real)
                    if N==120:
                        eq120.append(sorted((z,w) for z,w in zip(real,v) if w))
                        continue
                    if min(coefficients(gs,h,v,s,k/s))<0:
                        eq444.append('negative');continue
                    restrictions=[]
                    def solve(i,ar,br,vec):
                        if i==6:
                            if ar==br==0:restrictions.append(tuple(vec))
                            return
                        for m in range(1+min(ar//int(real[i]),br//v[i] if v[i] else ar)):
                            solve(i+1,ar-m*int(real[i]),br-m*v[i],vec+[m])
                    solve(1,145,12,[1])
                    if restrictions:
                        assert restrictions==[(1,1,0,0,0,2)] and frame.dot(gs[0][1],restrictions[0])==2
                        eq444.append('three-row')
                    else:eq444.append('no restriction')
    assert lines=={(37,12,3),(37,33,6),(37,159,34),(37,249,54),(37,303,66),(37,417,822),(37,444,219),(40,12,3),(40,120,57)}
    assert sorted(eq444)==['negative']+['no restriction']*4+['three-row']
    assert len(eq120)==4 and {tuple(row) for row in eq120}=={((25,4),(25,4),(32,5)),((13,2),(13,2),(44,7))}
    print('105 ordinary profiles, all fourth rows to 900, and both special finite induction tests verified.')

if __name__=='__main__':
    run()
