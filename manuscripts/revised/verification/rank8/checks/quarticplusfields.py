"""Field test with s >= t and signed supplementary lengths of degree <= 2."""
from functools import cache
from math import gcd,isqrt
from quartic import conductors
from quartic_field import Field

R=10**8
def up(n,m=1):
    return isqrt(n*R**2//m)+1

def cub(n,m):
    a,b=0,R
    while a+1<b:
        z=(a+b)//2
        if m*z**3<=n*R**3:a=z
        else:b=z
    return b

@cache
def pair(d):
    return up(gcd(d,2),d),up(gcd(d,4),d)

@cache
def cycdata(d):
    # V=Tr(F/F')-2, δ/w >= sqrt(V/(V+4)).
    v=next((k for k in range(1,100) if d*isqrt(k*(k+4)//d)**2==k*(k+4)),100)
    w={5:5,8:32}.get(d,v)
    return v,w,up(gcd(d,4),8*d)

def cycok(d,t,s):
    # t is the upper and s the lower endpoint.
    v,w,a=cycdata(d)
    if s<=t:w=v
    u=max(0,(R-2*t)//4)
    if u*u*w<=a*a*(w+4) and s-t<=2*(max(u,a)-isqrt(max(0,u*u-a*a))):return True
    return ((R-t)**2*v*w<=4*a*a*((v+4)*w+(w+4)*v)
            and s-t<=2*up(2*a*a,R*R))

def viable(ds,rough=False):
    d,b,c=ds
    cyc=b==c and not rough
    disc=d*b*c
    pmax0=cub(16,5*disc)
    Pmax=4*pmax0+sum(pair(g)[0] if not rough or i==0 else up(2,b)
                     for i,g in enumerate(ds))
    if 4*Pmax<R:return False
    p_d,q_d=pair(d)
    B=pair(b)[1] if cyc else up(4,b)
    P=pair(b)[0] if cyc else up(2,b)
    e=isqrt(d*R**2)*(1 if d%2==0 else 2 if d%8==5 else 0)
    A=up(4,d)
    N=1000 if cyc else 100
    for k in range(85*N//1000,N):
        t=max(85*R//1000,k*R//N);T=(k+1)*R//N
        if t>Pmax:break
        L=up(T,R)
        s=max(t,(R-L)//2,R//4)
        S=min((R+L+1)//2,Pmax)
        if s>S:continue
        if cyc and not cycok(d,T,s):continue
        u=min(T//4,cub(4*R,5*disc*t))
        p=min(u,pmax0)
        Q=max(R-2*T,2*t-R,R//2-T)
        B0=B
        if Q>T:
            r=7*R-(Q-T)**2*R//(T*(R-t))
            if r<0:continue
            B0=min(B,(B+isqrt(r*T)+1)*T//Q+1)
        x=min((T+q_d+1)//2,(T+B0+1)//2,2*u+B0)
        v=min(x,u+B0)
        y=max(0,(t-x-B0)//2,(t-isqrt(2*B0**2)-1)//4)
        h=1+(cyc or rough)
        r2=max(0,t+Q-up(4*h,b))
        g=(isqrt((7*R+4*r2)*R)-up(7))//4
        y=max(y,(t-up(h*gcd(b,4) if cyc else 4*h,b))//4,max(0,g)**2//(2*R))
        m=max(t-x,2*y)
        for _ in range(10):
            if y>0:
                F=up(d*(m*m+2*S*S),m*m)
                v=min(v,F*R//(y*b*b)+1)
            x=min(x,v+u,2*v)
            Pmax1=4*min(u,p,v)+2*P
            if cyc and m>B0:
                L=R-4*B0**2*m//(m*m-B0*B0)-1
                if L>x:
                    z=x*R//L+1
                    u=min(u,v*z//R+1)
                    x=min(x,v+u)
                    if z<R:
                        W=B0*(P*m+B0*S)*R//(m*y*(R-z))+1
                        Pmax1=min(Pmax1,4*u+2*(W+v))
            m=max(m,t-x)
            y=max(y,(m-B0)//2)
            f=max(0,s-Pmax1)
            if f>p_d:break
            err=4*x+2*up(7*x,R)
            Qh=min(R,up(8*T,R),q_d+err,A+err-t-e*f*f//R**2)
            if Q>Qh or Qh+3*R-4*t<=0:break
            if e:
                Pcap=up(A+err-t-Q,e)
                S=min(S,Pmax1+Pcap)
                if cyc:
                    pm=max(0,(s-Pcap)//2-2*min(u,p,v))
                    if 2*b*pm*pm>4*R*R:break
                    B0=min(B0,up(4*R*R-2*b*pm*pm,b*R*R))
            var=min((Qh+T-R//2)//6+1,R//4-(R-T)**2//(Qh+3*R-4*t))
            if var<0:break
            z=up(var,R)
            s=max(s,R//2-z);S=min(S,R//2+z)
            if s>S or cyc and not cycok(d,T,s):break
        else:return True
    return False

def fields():
    assert all(not viable((d,1600,1600),True) for d in (5,8,*range(12,400)))
    for ds in conductors(1600):
        if ds[0]>=400 or not viable(ds):continue
        yield Field(ds)
        if ds==(40,80,80):yield Field(ds,True)

if __name__=='__main__':
    F=list(fields())
    print('Fields',len(F),sum(k.cyclic for k in F))
    print([k.ds for k in F if k.cyclic])
