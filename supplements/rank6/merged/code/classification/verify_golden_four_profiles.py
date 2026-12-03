"""Coprime indicator, pivotal parity and two-moment certificates for four golden profiles."""
from fractions import Fraction as F
from itertools import product
from verify_quadratic_73_77 import frame,possible
from verify_quadratic_unit_orbits import admissible_parities


def coefficient(i,j,k,groups,fs,h,v,Q,s,parameter):
    value=s*h[i]*h[j]*h[k]+(h[i]*v[j]*v[k]+v[i]*h[j]*v[k]+v[i]*v[j]*h[k])/Q
    for f,(D,a,b) in zip(fs,groups):
        z=a[i]*a[j]*a[k]
        if D:
            z+=D*b[i]*b[j]*a[k]+abs(D)*(b[i]*a[j]+a[i]*b[j])*b[k]
        value+=F(z,4*f if D else f)
    value+=parameter*v[i]*v[j]*v[k]
    assert value.denominator==1
    return int(value)


def signs(groups,fs,h,v,Q,r,s):
    def compatible(P):
        return all(h[P[i]]==h[i] and v[P[i]]==v[i] and
                   all(a[P[i]]==a[i] and (not D or b[P[i]]==(-b[i] if D<0 else b[i]))
                       for D,a,b in groups) for i in range(6))
    dual,=filter(compatible,frame.perms)
    unique_noninvertible=any((x!=1 or y) and list(zip(h,v)).count((x,y))==1
                             for x,y in zip(h,v))
    for parity in range(2):
        allowed=[]
        for k in range(6):
            if dual[k]!=k:
                allowed.append((0,));continue
            invertible=h[k]==1 and v[k]==0
            positive=(k==0 or (invertible and unique_noninvertible) or
                      any(coefficient(i,dual[i],k,groups,fs,h,v,Q,s,r+parity)%2
                          for i in range(6)))
            allowed.append((1,) if positive else (-1,1))
        for nu in product(*allowed):
            if all(not f%2 or (frame.dot(a,nu)==(2 if D else 1) and
                               (not D or frame.dot(b,nu)==0))
                   for f,(D,a,b) in zip(fs,groups)):
                yield nu


def run():
    profiles=[(4,5,11,11),(5,5,11,11),(4,4,29,29),(4,4,38,38)]
    for p in profiles:
        fs=sorted(set(p),key=lambda f:len(frame.groups(f,p.count(f))))
        s=1-sum(F(1,n) for n in p)
        survived=set();found=False
        for groups,(h,v,r) in frame.search(p)[1]:
            Q=frame.dot(v,v)
            if not possible(s,Q,5,r) or not admissible_parities(s,Q,r,3):
                continue
            found=True
            for nu in signs(groups,fs,h,v,Q,r,s):
                survived.add(frame.dot(h,nu))
        assert found
        if p==(4,4,38,38):
            assert survived=={F(28,17),F(44,17)}
            # |t+4 delta.nu| >= |t|*(1+4h.nu) - 8 sqrt(5/D).
            assert (s-F(2,3500))*(1+4*min(survived))-F(31,100)>3
            assert F(320,3500)<F(31,100)**2
        else:
            assert not survived
    print('Four golden complementary profiles excluded by indicator and parity tests.')

if __name__=='__main__':
    run()
