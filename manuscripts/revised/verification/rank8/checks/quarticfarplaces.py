"""Three ordered conductor pairs with at least one twelve."""
from quarticfarpair import Fr, Pair, up, retained, err


def refine(d,g):
    for p,a,ns,G,l,h,L,H,cap in retained(d,g):
        if isinstance(p,Pair):
            if p.g==g:
                u=g*p.Y//p.n
                v=G[0].y
                b=Fr(G[0].c,p.m)
                if 2-a-b>cap+err+up(Fr(2,g)-Fr((u-v)**2,g*p.m**2)):continue
        elif set(p)&{5,7} or p==(6,6) and G[0].c==4:continue
        yield p,a,ns,G,l,h,L,H,cap


def run():
    if not __debug__:raise SystemExit('Assertions must be enabled')
    rows=[]
    for d,g in ((8,12),(12,5),(12,8)):
        for p,a,ns,G,*_ in refine(d,g):
            if isinstance(p,Pair):
                assert p==Pair(12,1,4,1,12,12) and G[0].c==8
                rows.append((d,g,0,12,8))
            else:
                r,s=p
                if r!=s:
                    assert all(b.c>1 for b in G)
                    if s==12:assert G[1].c==4
                    if p==(6,8):assert ns==(1,)
                else:
                    assert r==10 and G[0].c==6
                rows.append((d,g,r,s,G[0].c))
    assert len(rows)==10
    print('Conductor twelve, two short lengths and first indicator sum',sorted(rows))


if __name__=='__main__':run()
