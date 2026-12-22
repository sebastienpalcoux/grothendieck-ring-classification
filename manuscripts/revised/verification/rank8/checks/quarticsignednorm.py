"""Fourier bound on a quartic ordinary complementary reciprocal."""
from math import isqrt
from quarticsignedratio import fields
from quartictracedual import fields as all_fields

# All quantities below are multiplied by M. Use exact lower bounds,
# except for explicit upper bounds as marked.
M=10**9
def upper(x):return isqrt(x)+1

def conductors():
    # If b,c are the faithful conductors, the bound decreases with b,c.
    yield (5,15,15)
    yield (5,20,20)
    yield (8,16,16)
    for d,b,c in fields():
        if b<c:
            yield d,b,c

def bound(g,Z):
    if g%2:
        if g*Z**2>M*M:return -1
        if g==15:return upper((M*M-isqrt(g*M*M)*Z//2)//g)
        return upper(M*M//g)
    a=2*M*M-isqrt(g*M*M)*Z
    return upper(a//g) if a>=0 else -1

def test(d,b,c):
    cases=0;remain=0
    step=M//2000
    for t in range(3*M//10,57*M//100,step):
        T=t+step
        Q=max(M-2*T,2*t-M,6*t*t//M-7*T+2*M,4*t+M*M//T-4*M)
        if d==5 and max(Q,t)>upper(M*M//5)+2:continue
        a=2*M*M-isqrt(d*M*M)*(t+Q-1)
        if a<0:continue
        A=upper(a//(2*d if d==5 else d))
        for w in range(200):
            J=max(M//50,(t-A*(w+1)//200)//2)-1
            H=max(0,(M-T-A*upper(40000-w*w)//200)//2-2*(M//1000)-1)
            Z=t*M//(upper(4*J*J+M*M+4*T*M)-2*J)-2
            B,C=bound(b,Z),bound(c,Z)
            if B<0 or C<0:continue
            cases+=1
            if 4*(J*J+H*H)<=(B+C)**2:remain+=1
    return cases,remain

def triples():
    for K in all_fields():
        for j in K.axes:
            d=K.ds[j-1]
            if d not in (5,8,12):continue
            b,c=tuple(g for a,g in enumerate(K.ds,1) if a!=j)
            yield d,b,c



def check_bounds(d,b,c):
    rows=[]
    step=M//2000
    for t in range(3*M//10,57*M//100,step):
        T=t+step
        Q=max(M-2*T,2*t-M,6*t*t//M-7*T+2*M,4*t+M*M//T-4*M)
        if d==5 and max(Q,t)>upper(M*M//5)+2:continue
        a=2*M*M-isqrt(d*M*M)*(t+Q-1)
        if a<0:continue
        A=upper(a//(2*d if d==5 else d))
        J=max(M//50,(t-A)//2)-2
        Z=t*M//(upper(4*J*J+M*M+4*T*M)-2*J)-2
        B,C=bound(b,Z),bound(c,Z)
        if B<0 or C<0 or 2*J>B+C:continue
        assert t-(B+C+1)//2-1>4*M//100,(d,b,c,t,J,B,C)
        if b==c:
            L=bound(b,t-M//500-2)
            assert L<0 or 2*L**2<(t-M//2000)**2,(d,b,c,t,J,B,C,L)
        rows.append((t,J,Z))
    return rows

def run():
    N=T=0
    for K in conductors():
        a,b=test(*K)
        N+=a
        T+=b
    print("Quartic ordinary complementary orbit, intervals",N,T)
    assert N==414308 and T==0
    remain=[K for K in triples() if check_bounds(*K)]
    print('Ordinary height, fields with distinguished involution',remain)
    assert len(remain)==9
    assert {tuple(sorted(x)) for x in remain}=={
             (8,12,24),(5,8,40),(5,12,60),
             (8,16,16),(5,15,15),(5,20,20),(5,40,40)}


if __name__=='__main__':
    run()
