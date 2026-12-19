"""Ruling out one orbit of four moving positions in the signed order at eight."""
from silvertwoshort import parameters
from signedone import divs,scales
from silvertwodirect import static,final
from silverdata import f,B,T,C,M
from math import gcd,lcm,isqrt

def rows(F):
    for n,e,q,d,s in parameters(F):
        v=C[e]
        U=q*C[n]
        base=max(100001,(1000*U+500)//501,isqrt((16*q*q*(T[n]-2)//B[n]+8*(T[e]-2)//B[e])//4))
        high=2000*v-1
        if base>high:continue
        S=F*s
        if S%2:continue
        step=lcm(q*f.Hn[n],f.Hn[e],F)
        R=divs(gcd(S,M[e],(F*v if F!=1 else S)))
        for i in range(2,n):
            if C[i]*R[-1]+v<(base+1)//2:continue
            if C[i]*2+v>high:break
            G=S*abs(T[e]-T[i])
            if G and (G<base or G%step):continue
            for z in R:
                if z*C[i]+v>=high:break
                if z%2 or (z//2)*B[e]%B[i] or z*z*B[e]==4*B[i]:continue
                A=z*C[i]+v
                r=z//2
                a=max(A+1,base,5001*r)
                b=min(2*A,high)
                if a>b:continue
                if F!=1:
                    k,t=divmod(A*F,F-2)
                    if t or not a<=k<=b or k%step or k%r:continue
                    a=b=k
                h=lcm(step,r*f.H0[i])
                L=gcd(G,4*F*d*d*(z*z*B[e]//B[i]-1)//B[e],M[e]+z*M[i])
                if L<a or L%h:continue
                for k in scales(L,h,a,b):
                    if pow(k//q,q.bit_length(),q):continue
                    for g,u in (static(k,k-A) if F==1 else [(F,F)]):
                        if final(n,e,q,k,i,k//r,i,r,g,u):
                            yield ((e,k),(i,k//r),(i,k//r)),n,q,(g,u)

def run():
    for FF in [[1],range(8,128,4)]:
        W=sorted(set(p for F in FF for p in rows(F)))
        print("Eight, identical supplementary evaluations, clearing starting at",FF[0],len(W))
        assert not W


if __name__=='__main__':
    run()
