"""Two supplementary pairs at discriminant five, intermediate dimension mass."""
from goldsigntiny import square,fixed
from goldsignfour import B,C,T,M,f,base,opts,data,Q,root
from math import lcm
from goldsignsmall import reduction

def tests(a):
    t=Q(1,a)
    H=4*(3*t+root(7*t))
    for p in fixed(t,400):
        g,h,A,D,x,r,v,R=p
        if not r or g==h==5:continue
        if sum(8*(Q(1,8)-Q(1,b))**2 for b in (g,h) if b%2 and b%3)>H/4:continue
        if g!=h and any((g%q==0 and (g//q)%q or h%q==0 and (h//q)%q)
                          and ((g+h)%(q*q) or (A-D)%q) for q in (3,7,13,17,23,37,43,47)):
            continue
        yield p

def labels(a,Y):
    t=Q(1,a)
    H=4*(3*t+root(7*t))
    L=list(tests(a))
    print("  static records",len(L))
    assert not [p for p in L if (p[4]-t-Q(4,Y))**2<=Q(2,5) and p[5]<=root(Q(2,5))+root(p[6]*(t+Q(8,Y)))]
    for i,k in base(Y,40):
        w,d,u=data((i,k))
        if 2*w+root(8*w)+root(H)<1:continue
        if k%2 and w*(T[i]-1)>8:continue
        for g,h,A,D,x,r,p,R in L:
            y=x-w
            if y<=Q(1,40) or y>Q(501,1000) or 2*w+root(p*w)+root(R)<1:continue
            v=min(u,2*(y.denominator*t)**2/(y-t))
            if d*d+5*max(0,y-t-2*v)**2>1:continue
            if r>root(Q(2,5))+root(p*(t+4*u+4*v)):continue
            rep=0<x-2*w<=t
            for q,e,c,_ in opts((i,k))+(opts((i,k),2) if rep else []):
                s=R-(q+2*w-1)**2
                if s<0 or p<c or abs(r-q+2*y-1)>root(s)+H/4:continue
                if (r-q)**2>y*(p-c):continue
                def cost(l):
                    err=l*(t+2*v)+root((t+4*v)*(p-c))
                    return (l+1)**2-(l*d+e)**2-5*max(0,abs(l*y+r-q)-err)**2
                if cost(0)<0:continue
                O=min(cost(1)/10,cost(2)/40,Q(1,5))
                if O<=0 or (k%2 and 5*O<d*d):continue
                if (i,k)==(1,2) and not any(0<y-vv<=t for vv in (Q(1,10),Q(3,50))):continue
                par=None
                if g!=h and not rep:par=next(x for x in (0,1) if square(5*B[i]*B[x]*g*h))
                yield (g,h,i,k),y.numerator,y.denominator,lcm(g,h,k),par,i
                break


def valid(P,fs,n,q):
    (e,k),(i,b),(j,c)=P
    g,h=fs
    if not (j<n and i<n and max(i,j)>=2):return False
    if any(k%a or (k//a)*B[e]%B[y] or a%f.H[y] for y,a in P):return False
    if any(v&(v-1)==0 for v in fs) and e%3:return False
    if q*C[n]+k//b+k//c+k//g+k//h>k:return False
    if sum(5*(T[y]-2)//B[y]*(k//a)**2 for y,a in P)>k*k:return False
    if any(sum(M[y]*(k//a)*T[y]**v for y,a in P)%k for v in (0,1,2)):return False
    if any(a%2 and (T[y]-1)*C[y]>8*a for y,a in P):return False
    return reduction(P,fs,n,q)

def spectra(D,a,tt):
    for (g,h,i,b),n,e,j,q,l,k in f.two_free(D,tt,50):
        if k<=10**5 or k<a*C[e]:continue
        P=((e,k),(i,b),(j,k//l))
        if valid(P,(g,h),n,q):
            yield P,(g,h),n,q

def run():
    for a,tt,Y in [(100000,1200000,600),(20000,100000,1000),
                   (5000,20000,1000),(2000,5000,3000)]:
        L=sorted(set(labels(a,Y)))
        V=list(spectra(L,a,tt))
        print("Five, two supplementary pairs, medium mass",a,tt,Y,
              len(L),max(r[3] for r in L),len(V))
        assert not V

if __name__=='__main__':
    run()
