"""Two ordinary cubic orbits without a positive conjugate."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

from cubiccolumns import congruent,rows,tabs,v2
from cubicmixed import gram,pairs,params,ptest,scalar_test,tritem,uvalues


def projected(row,R,F,J):
    S=1-Q(1,F)-Q(1,J)
    L=S*S/2+3*Q(1,F*F)+3*Q(1,J*J)
    O=min(S*S/8,(S-Q(1,4))**2/4+Q(1,112))
    return scalar_test(row,R,L,O)


def contributions(row,C,V,F,J,a,b,e,n,j):
    f,g=row[:2]
    for u,v in product(*(uvalues(row,i,e,n,0,(0,0,0,0)) for i in (0,1))):
        l=f-a[0]-b[0]-3*u
        m=g-a[1]-b[1]-3*v
        if l%3 or m%3:continue
        l//=3
        m//=3
        # Galois constancy, integrality and parity at the other triple.
        if any(i%2!=(j==e) or (i<<j)%(1<<v2(w))
               or ((i<<j)>>v2(w))%2!=(e==v2(w)) for i,w in ((l,f),(m,g))):
            continue
        if u*g+v*f>=f*g:continue
        X=((u,v),(l,m),a[:2],b[:2])
        yield ptest(row,C,V,gram(X,(3,3,1,1)))


def run():
    lists=Counter()
    stages=Counter()
    for row in rows():
        odd=next((x for x in row[:2] if x%2),0)
        assert 2-Q(1+row[2],row[0])-Q(1+row[3],row[1])>=Q(37,32) or not any(tabs(row))
        for B,e,d,C,V,rec,R in tabs(row):
            for F in ((odd,) if odd else (4,8)):
                for J in range(4 if odd else F,200,4):
                    if not projected(row,R,F,J):continue
                    lists[F,J]+=1
                    if odd:
                        assert J==4 and e>=3
                        continue
                    if F==4 and (v2(J)<=2 or B[1]):continue
                    if F==8:
                        assert J==8 and not B[1]
                    assert not any(B)
                    stages['shape']+=1
                    old=2*max(map(v2,row[:2]))
                    new=2*max(v2(F),v2(J))
                    for E,H in params(e,d,old,new):
                        if F==4 and v2(J)!=E:continue
                        if F==8 and E<3:continue
                        if not congruent(row,E,H,rec):continue
                        stages['valuations']+=1
                        opt=[pairs(row,h,E,H,0,B,C) for h in (F,J)]
                        for a,b in product(*opt):
                            if F==J and b<a:continue
                            stages['columns']+=1
                            RR=rec+(tritem(row,F,a),tritem(row,J,b))
                            if not congruent(row,E,H,RR):continue
                            stages['traces']+=1
                            if F==4:
                                vals=((E,j) for j in range(2,E))
                            else:
                                vals=((i,i) for i in range(3,E+1))
                            for n,j in vals:
                                for ok in contributions(row,C,V,F,J,a,b,E,n,j):
                                    stages['integral']+=1
                                    if ok:stages['surviving']+=1
    print("Two ordinary triples",sorted(lists.items()))
    print("Ordinary triple exclusions",sorted(stages.items()))
    assert stages['surviving']==0


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
