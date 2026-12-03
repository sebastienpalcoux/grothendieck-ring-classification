"""Norm and trace-dual certificates for rank-six sextic dimensions of even norm.

Run alongside sextic_odd.py. The ellipsoid, field and square-root routines
are the same exact ones used for the odd-norm calculation.
"""
from sextic_odd import F, field, isqrt, lcm, points, prod, sp, upper_sqrt


def bounded_candidates():
    table=[(5,[7,9,13,19,31,37,43]),(8,[7,9,13,19,31,37,43]),(13,[7,9,13]),(17,[7,9,13]),
           *((a,[7,9]) for a in [29,37,40,41]),(65,[7,13]),(104,[7,13]),
           *((a,[7]) for a in [53,61,73,85,89,97,101,109,136])]
    out=[]
    for a,bs in table:
        for b in bs:
            c=lcm(a,b)
            disc=a*b**2*c**2
            conductors=[c,b,a,b,c]
            variance=sum(F(1,q) for q in conductors)
            single=(1-sum(upper_sqrt(F(1,q)) for q in conductors))/6
            m1=(1-upper_sqrt(F(3,c))-upper_sqrt(F(1,b)))/3
            m2=(1-upper_sqrt(F(1,c))-upper_sqrt(F(1,b))-upper_sqrt(F(1,a)))/3
            m3=(1-2*upper_sqrt(F(1,b)))/3
            pairs=[m1,m2,m3,m2,m1]
            limit=1500 if single<=0 else int(1/single)+1
            max_norm=0
            for d in range(6,limit+1):
                if (single>0 and single>F(1,d)):
                    continue
                lo,hi=F(1,d+1),F(1,d)
                tail=1-hi
                if tail**2>5*(1+variance)/6: continue
                lower=[lo]+sorted(max(lo,w-hi) for w in pairs)
                for j in range(1,6):
                    basic=(1-upper_sqrt(variance*F(5-j,j+1)))/6
                    conditioned=(tail-upper_sqrt(F(5-j,j)*(5*(1+variance)/6-tail**2)))/5
                    lower[j]=max(lower[j],basic,conditioned)
                if sum(lower)>1: continue
                bound=1/(prod(lower[:-1])*(1-sum(lower[:-1])))
                max_norm=max(max_norm,int(bound))
            for h in range(1,isqrt(max_norm//disc)+1):
                n=h*h*disc
                if n%2:continue
                for ell,val in sp.factorint(n).items():
                    e=(2 if a%ell==0 else 1)*(3 if b%ell==0 else 1)
                    if val%(6//e):break
                else:
                    out.append((a,b,h))
    return out



def nonuniform(a,b,h):
    c=lcm(a,b);dsc=a*b*b*c*c;n=dsc*h*h
    one,mul,_,gal,mats,tau,Gram=field(a,b);one=list(map(int,one));gram=sp.Matrix(Gram)
    mult=lambda x: sum((int(l)*sp.Matrix(M) for l,M in zip(x,mats)),sp.zeros(6))
    # gamma generates the quotient of (D) by the different. Unramified
    # factors contribute a rational factor, norm 2^6, 3^6 or 4^6.
    primes=sp.factorint(h);gamma=sp.eye(6)
    for ell,pow_h in primes.items():
        if a%ell and b%ell:
            assert pow_h%3==0;gamma*=ell**(pow_h//3)
        elif b==7 and ell==7:
            # The periods at seven are the three cosines 2cos(2kpi/7).
            beta=sp.Matrix([1,0,0,0,0,0]);gamma*=mult(2*sp.Matrix(one)-beta)**pow_h
        elif b==9 and ell==3:
            beta=sp.Matrix([0,1,0,0,0,0]);gamma*=mult(2*sp.Matrix(one)-beta)**pow_h
        else: raise NotImplementedError((a,b,h))
    assert gamma.det()==h**2
    P=gamma.inv()*gram.inv();metric=P.T*gram*P; chan=sp.Matrix([tau.tolist()])*P
    s=lcm(*[int(y.q) for y in chan]);chan=[int(s*y)for y in chan]
    den=lcm(*[int(y.q) for y in P]);A=(P*den).tolist();A=[[int(v)for v in row]for row in A]
    variance=sp.Rational(2,c)+sp.Rational(2,b)+sp.Rational(1,a)
    bnd=(1+variance)/6;target=F(den**6,n)
    assert target.denominator==1
    GalK=sp.Matrix(gal);seen=set();counts=[0,0,0];hits=[]
    for t in points(metric,chan,s,bnd):
        counts[0]+=1;x=tuple(sum(y*l for y,l in zip(row,t))for row in A)
        if x in seen:continue
        v=sp.Matrix(x);orb=set()
        for i in range(6):orb.add(tuple(v));v=GalK*v
        seen.update(orb)
        if len(orb)<6:continue
        counts[1]+=1
        if mult(x).det(method='domain-ge')==target:
            counts[2]+=1;hits.append(min(orb))
    if hits:
        assert (a,b,h)==(5,9,8) and hits==[(1,5,7,8,-5,-4)]
        x=sp.Matrix(hits[0])/den
        C=[(x.T*gram*(GalK**j)*x)[0] for j in range(4)]
        assert C[0]+C[1]-C[2]-C[3]==sp.Rational(7,60)>sp.Rational(1,c)
    return tuple(counts)

if __name__=='__main__':
    triples=bounded_candidates()
    expected=[(5,7,8),(5,7,56),(5,7,64),(5,9,8),(8,7,1),(8,9,1)]
    print('field/index triples',triples,flush=True)
    assert triples==expected
    for (a,b,h),want in zip(triples,[(123,20,0),(687,114,0),(3108,516,0),
                                     (135,22,1),(3,0,0),(7,1,0)]):
        got=nonuniform(a,b,h)
        print('trace-dual census',a,b,h,got,flush=True)
        assert got==want
