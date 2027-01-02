"""Exact bounds for the last inequalities in section 8.2."""
from upper_sieve import Q,B,up,product,modes,endpoints,cost,norm,lcm,delta,keep,ceil,floor,isqrt
from math import prod
def component(a,b,k,D,P,Y,J):
    # P,Y arrays in positions 0..5. Include all signs, ramified ternary
    # conductor and the restricted ternary factor at the quadratic line.
    theta3=(4*k if a==13 else -k)%6
    dyadic=[(1,1),(-Q(1,2),1),(0,-1),(0,0)]
    ternary=[(1,1),(-Q(1,3),1),(0,1)]
    if b==7 and k==3:ternary=[(1,1)]
    terms=[]
    if D%3==0:
        terms.append((3*J)**2)
        ternary=[(1,0)]
    for (r,t),(u,v) in product(dyadic,ternary):
        co=[(x*r*u,k*j) for j,x in enumerate(P)]+[(x*t*u,k*(j+1)) for j,x in enumerate(Y)]+[(J*r*v,theta3)]
        terms.append(norm(co))
    return up(Q(max(terms),D))
def compare(a,b,D,s,q,x,y,J=0,z=(0,)*5,unit=None):
    P=[Q(x)]+[-Q(t)**2 for t in z]
    if unit is not None:P[unit]=1
    Y=[Q(y)]+[2*Q(t) for t in z]
    penalty=sum((1+(k<3))*component(a,b,k,d,P,Y,J) for k,d in enumerate((lcm(a,b),b,a),1))
    return ((sum(P)+J)*s+sum(Y)*q-penalty)/6-P[0]/D-Y[0]*up(Q(7,D))
def report(x):return floor(10**9*x)
def ratios():
    for a,f,N,h,tests in [
          (8,49,lcm(49**6,49*delta(8,7)),Q(1,10**7),[(25,25,25,5,0)]*3+[(160,160,160,20,0),(25,25,25,5,0)]),
          (77,7,lcm(7**6,7*delta(77,7)),Q(14,100000),[(14,16,12,2,0)]*5),
          (28,7,112**6,Q(2,10**6),[(3,4,4,2,2),(8,4,4,4,0),(3,7,2,Q(11,2),0),(3,4,4,2,2),(10,5,5,5,0)])]:
        m=next(modes(a,7))
        s=1-Q(1,f)
        assert endpoints(m,f,s,N)[0]<h
        margins=[]
        for j,(A,C,U,R,T) in enumerate(tests,1):
            X=(A+C+U+R+T-1)*s
            for k,(d,l) in enumerate(m,1):
                X-=Q((1+(k!=3))*cost(d,l,'joint',A,C,U,k*j,R,T,True),B)
            x=X/6-(A+C+U)*h-U*up(6*h)
            assert x>Q('0.004') and (not T or x>Q('0.189'))
            margins.append(report(x))
        print('Ratio lower bounds (billionths)',a,margins)
    assert not keep(next(modes(28,7)),7,7,Q(6,7),112**6,True)
    assert not keep(next(modes(56,7)),7,7,Q(6,7),8*112**6)
def main():
    ratios()
    for a,b,f,D in [(5,7,16,5*10**9),(5,9,16,5*10**9),(13,13,13,4*10**8),(13,13,16,4*10**8),(5,7,121,121**2*10**6)]:
        s=1-Q(1,f)
        N=143**6 if f==13 else (32 if f==16 else f)**6*delta(a,b)
        tau=2 if f%2==0 else 1
        q=1-Q(tau,f)
        m=next(modes(a,b))
        h,L,lo=endpoints(m,f,q,N,True)
        assert D*h<1
        # For all f>=121 the floors stay at least as strong by monotonicity
        # of the running partial sums and the log-product lower bound
        # using the old list. Retain the explicit old list for all these f.
        assert N*prod(L)>D
        theta=Q('0.055') if b==13 else Q('0.06')
        odd=min((2*s-sum((1+(k<3))*up(Q(norm([(1,0),(1,k*j)]),d)) for k,(d,_) in enumerate(m,1)))/6-h for j in (1,3,5))
        both=min(compare(a,b,D,s,q,2,Q(3,4),unit=j) for j in (2,4))
        assert min(odd,both)>theta
        A,C={7:('2.358','0.626'),9:('3.5','1.75'),13:('2','1.25')}[b]
        w=compare(a,b,D,s,q,A,C,1)
        gamma=Q(1,6) if f>=121 or b==9 else (Q('0.1395') if b==7 else Q('0.126'))
        test=Q('0.1675') if gamma==Q(1,6) else (Q('0.1401') if b==7 else Q('0.128'))
        assert w>test
        E=2*up(max(19,f))
        def gap(r):
            return max(up(r/D)+E*up(up(1/(r*D))),r+E*up(1/(r*D)))
        assert gap(gamma)<test
        if f==16:
            assert compare(a,b,D,s,Q(1),A,C,1)>Q('0.152')
            if b!=9:assert gap(Q('.15'))<Q('.152')
        print('W and gap (billionths)',a,b,f,report(w),report(gap(gamma)),'p off zero >',report(min(odd,both)),'billionths')
        if gamma==Q(1,6):continue
        eta=up(Q(1,D))
        lo=7-Q(tau*tau,f)-(eta+up(6)-2*gamma/up(gamma))**2
        hi=(q*q+Q(1,a)+Q(2,b)+Q(2,lcm(a,b)))/(6*theta)
        assert lo>hi
        p=Q('0.0004' if b==7 else '0.0015')
        assert E*up(1/(gamma*D))<p
        def envelope(u):
            X=u*(1-5*u)
            return 6-Q(tau*tau,f)-12*u-10*X/up(X)+6*eta**2+5*eta+8*p
        ub=max(envelope(gamma),envelope(Q(1,6) if f==13 else Q('0.15')))
        args=('18.25','7.25',8,('1.25',1,1,'0.4',1)) if b==7 else (16,11,8,(2,1,1,1,1))
        lb=compare(a,b,D,s,q,*args)
        limits={(7,16):('2.028','2.026'),(13,13):('2.37','2.27'),(13,16):('2.22','2.10')}
        l,u=map(Q,limits[b,f])
        assert lb>l>u>ub
        print('Energy bounds in billionths, lower',report(lb),'upper',ceil(ub*10**9),'gap at least',report(lb-ub))
if __name__=='__main__':main()
