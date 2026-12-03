"""Exact first/second moment bounds for rational complementary cubic spectra."""
from fractions import Fraction as Q
from verify_sextic_harmonics import sqrt_upper,harmonic_bound

def check(c,s,q,t,m,u,y):
    u,y=Q(u),Q(y)
    v=sqrt_upper(Q(m)*t)
    # harmonic_bound gives |(1/u)b+b2|; rescale to |b+u*b2|.
    B,F=harmonic_bound(c,Q(-1,2),1/u,y/u,7 if c==7 else 3 if c==9 else 13)
    lhs=(s-3*t + u*(q-3*t))/2-3*u*v/2
    rhs=u*(B-F*((s-3*t)/2)**2)
    assert F>=0 and lhs>rhs,(c,s,q,t,m,u,y,float(lhs-rhs))

def verify():
    for codegree,c,u,y in [(7,7,'0.875','0.9'),(9,7,'0.875','0.9'),(9,9,'0.725','1.5')]:
        s=1-Q(3,codegree)
        check(c,s,s,Q(1,3500),5,u,y)
    T=256
    t=Q(169,T**3)
    # For one complementary denominator >=T the Fourier inequality gives s>49/100.
    # The smaller reciprocal off the large Perron branch exceeds 1/13.
    s0=Q(49,100); p=Q(1,3500)
    assert s0/2-p/2>Q(1,13)
    assert 3*(s0/2-p/2-Q(1,13))**2>Q(1,7)-(s0-3*p)**2/4
    for h,c,u,y in [(3,7,'1.05','1'),(3,9,'.4','1.25'),(4,7,'.9','.95')]:
        s=1-Q(1,h)-Q(2,T)
        l=Q(1,h) if h==3 else Q(1,2)
        q=1-l-Q(2,T)-sqrt_upper(Q(6,T))
        check(c,s,q,t,3,u,y)
    for f,c,u,y in [(4,7,'7.95','1.3'),(4,9,'7.95','8.45'),(4,13,'7.95','1.8'),
                    (7,7,'1.55','1.15'),(8,7,'.95','.95')]:
        s=1-Q(2,f)-Q(1,T)
        l={4:0,7:Q(2,7),8:Q(1,2)}[f]
        q=1-l-Q(1,T)-sqrt_upper(Q(3,T))
        check(c,s,q,t,3,u,y)
    print("Three rational-codegree cubic-factor exclusions and eight large-denominator exclusions verified.")

if __name__=="__main__":verify()

if __name__=="__main__":
    u=Q(17,10)
    B,F=harmonic_bound(19,Q(-1,2),1/u,Q(77,40)/u,19)
    t=Q(1,10000)
    s=Q(1,4)
    q=Q(1,2)
    assert (s-3*t+u*(q-3*t))/2-3*u*sqrt_upper(3*t)/2>u*(B-F*((s-3*t)/2)**2)+Q(23,1000)
    assert sqrt_upper(63)/36<Q(1,4)-3*t/2-3*sqrt_upper(3*t)/2
    print("All higher four-self-dual cyclic cubic conductors excluded.")
