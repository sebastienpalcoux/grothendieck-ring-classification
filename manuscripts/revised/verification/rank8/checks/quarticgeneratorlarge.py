"""A long signed pair at a cyclic generator. Integer intervals, no search data."""
from quarticfarpair import (Fr, R, Pair, choices, err, gcd, isqrt, mass,
                            quadratic_rays, rationals, sf, small, up)


def genpairs(d):
    for r,s,a in rationals(8):
        if r!=s and sf(r*s) not in (1,sf(d)):continue
        yield (r,s),a
    for n,X,Y,V in quadratic_rays(d,300,1):
        if not Y:continue
        for m in range(1,600//X+1):
            if (600-m*X)**2<m*m*Y*Y*d:continue
            p=Pair(d,n,X//n,Y,V-2,m)
            if Fr(85,1000)<=mass(p)<Fr(623,1000):yield p,mass(p)


def retained(d):
    T=up(Fr(8,{8:16,5:20}[d]))+Fr(1,10**8)
    for p,a in genpairs(d):
        pair=isinstance(p,Pair)
        z=1-a
        lower=1-T
        upper=min((1+T)/3,z-Fr(85,1000))
        v=Fr(gcd(d,4),2*d)
        if pair:
            delta2=a*a*p.V/(4+p.V)
            v-=delta2
        lower=max(lower,z-up(v)-small)
        if upper<lower:continue
        for G in choices(p):
            b=sum(Fr(i.c,i.m) for i in G)
            if pair:
                y=G[0].y;e=p.g*p.Y//p.n
                if (e+abs(y))**2>2*p.m*p.m:continue
                Z=up(Fr(2,d)-Fr((e-y)**2,d*p.m*p.m))+err
            else:Z=up(Fr(2,d))+err
            if a+b<2-T-Z:continue
            Qhi=T-lower
            base=sum(Fr(4*i.a*i.a,i.m*i.m*i.l) for i in G)
            t=max(lower,min(upper,2*z/3))
            Qlo=max(0,1-2*upper,2*lower-1,2*(base+t*t+2*(z-t)**2)-1)
            if Qlo>Qhi:continue
            B=sum(Fr(4*i.c*i.c,i.m*i.m*i.l) for i in G)
            C=sum(Fr(4*(2*i.a+i.c)**2,i.m*i.m*i.l) for i in G)
            if Qlo**2+B+2*max(0,1-b-Qhi)**2>1:continue
            if C+2*max(0,2*(z-upper)+1-b-Qhi)**2>4:continue
            yield p,a,G,lower,upper,Qlo,Qhi,T


def passes(d,row,step=500000):
    p,a,G,lo,hi,L,H,T=row
    if sum(x.cost for x in G)>8*R:return
    err0=20001+isqrt(4*R*(8*R-sum(x.cost for x in G))//10**5)
    A=int(R*a)
    B=int(R*sum(Fr(i.c,i.m) for i in G))
    P=sum(4*(R*i.a)**2//(i.l*i.m*i.m) for i in G)
    Q=sum(4*(R*i.c)**2//(i.l*i.m*i.m) for i in G)
    C=sum(4*(R*(2*i.a+i.c))**2//(i.l*i.m*i.m) for i in G)
    C1=sum(4*(R*(2*i.a-i.c))**2//(i.l*i.m*i.m) for i in G)
    assert B>=0
    c=(T*R).__ceil__()
    # All first moments are scaled by R and squares by R**2.
    # h,j denote Q +/- (2t-1). Bound their concave parabolas at the upper ends.
    def good(hl,hu,jl,ju):
        for l,J,B in K:
            q=2*l*(4-l)
            uf=4*(2*J+B)
            vf=4*(2*J-B)
            if max(0,l*(2*R-hu)-uf-14,uf-l*(2*R-hl)-14)**2>q*hu*(2*R-hu):return False
            if max(0,l*jl-vf-14,vf-l*ju-14)**2>q*ju*(2*R-ju):return False
        return True
    K=[(i.l,R*i.a//i.m,R*i.c//i.m) for i in G]
    K.append((2,A,B))
    for t in range(int(lo*R),int(hi*R)+1,step):
        u=t+step
        m=max(0,int(L*R),R-2*u,2*t-R)
        # Cover the entire upper end of the last real interval.
        n=min((H*R).__ceil__(),c-t)
        if m>n:continue
        j=R-u-A-1
        m=max(m,2*(t*t+2*j*j+P)//R-R)
        if m>n:continue
        hl=max(0,m+2*t-R);hu=n+2*u-R
        jl=max(0,m-2*u+R);ju=min(R,n-2*t+R)
        assert 0<=hu<=R and 0<=ju<=R
        if not good(hl,hu,jl,ju):continue
        for z in range(m,n+1,step):
            w=min(n,z+step)
            f=R-w-B-1
            if Q+z*z+2*max(0,f)**2>R*R:continue
            hl=max(0,z+2*t-R);hu=w+2*u-R
            jl=max(0,z-2*u+R);ju=min(R,w-2*t+R)
            if not good(hl,hu,jl,ju):continue
            if C+2*max(0,2*j+f)**2+hl*hl>4*R*R:continue
            if C1+2*max(0,2*j+B+z-R)**2+jl*jl>4*R*ju:continue
            B0=20 if d==5 else 16
            U=0
            if isinstance(p,Pair):
                U=2*(R*(p.Y*d//p.n-G[0].y))**2//p.m**2
            # Faithful conductor and the quadratic mode, in that order.
            V=2*R*R+100*R-(t+z)*isqrt(B0*R**2//2)
            if V<0:continue
            Sl=R//2-isqrt(max(0,(u+w-R//2)*R//6))-1
            O=max(0,Sl-2*isqrt(V//B0)-8)
            if U+2*d*max(0,j+f-err0)**2+(4 if d==5 else 2)*d*O*O>4*R**2:continue
            yield t,z


def run():
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    answers={
        5:{((5,20),(1,8)), ((6,24),(2,8)), ((8,10),(2,4)),
           (Pair(5,1,3,1,5,12),(8,))},
        8:{((5,10),(1,4)), ((5,20),(1,8)), ((6,6),(4,)),
           ((6,12),(2,4)), ((6,24),(2,8)), ((6,48),(2,16)),
           ((6,54),(2,18)), (Pair(8,2,2,1,4,6),(4,))}}
    for d in (5,8):
        rows=list(retained(d))
        assert len(rows)=={5:33,8:32}[d]
        out=[]
        for row in rows:
            if next(passes(d,row),None) is None:continue
            assert all(x.y==0 for x in row[2])
            out.append((row[0],tuple(x.c for x in row[2])))
        assert set(out)==answers[d] and len(out)==len(answers[d])
        print("Quadratic conductor, preliminary lists, survivors",d,len(rows),len(out))


if __name__=="__main__":
    run()
