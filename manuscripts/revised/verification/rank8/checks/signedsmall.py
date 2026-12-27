"""Quadratic signed and ordinary codegree sums, small discriminants.

A moving slot is (index, multiplier), in the notation of Section 12 of
the rank-seven paper. Both orders are commutative. All tests are necessary
only, so that the numbers of records can be checked before applying any
relation between actual character rows.
"""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement as reps
from math import gcd, isqrt, lcm, prod

from integral import factors
from signedone import Field, divs
from signedhigh import trace_gcd


def slot_key(r):
    # slots() uses increasing index, then decreasing multiplier.
    return r[0], -r[1]


class Small(Field):
    def __init__(self,c):
        super().__init__(c)
        assert c in (5,8,12)
        self.H0 = [prod(p**((v+1-(b%p==0))//2)
                        for p,v in factors(c)) for b in self.B]
        self.Hn = [lcm(h, 1 if self.B[i]%2==0 else 2)
                   for i,h in enumerate(self.H)]

    def big(self,i,a,L):
        # Is the larger conjugate greater than L?
        t = a*self.B[i]*self.C[i]
        return t > 2*L or L*L-L*t+a*a*self.B[i]<0

    def dimensions(self,L):
        # Maximal signed dimension E at most L.
        c,T,B,C = self.c,self.T,self.B,self.C
        # C_i and B_i*C_i increase on each parity separately.
        # Consecutive indices can decrease at discriminants 5 and 12.
        for e in range(len(T)):
            x=C[e]*B[e]
            if x>2*L:
                continue
            for k in range(self.Hn[e],2*L//x+1,self.Hn[e]):
                if self.big(e,k,L) or 4*C[e]>k:
                    continue
                for n in range(max(3,e+1),len(T)):
                    if 2*C[n]>k:
                        continue
                    for q in divs(k):
                        if 2*q*C[n]>k:
                            break
                        if (q*B[e]%B[n] or (k//q)%self.Hn[n]
                            or c*q*q*(T[n]-2)>gcd(c,2)*B[n]*k*k):
                            continue
                        a=q*q*B[e]//B[n]
                        if a*a+1>=a*T[n-e] or pow(B[n]*(k//q),k.bit_length(),k):
                            continue
                        yield n,e,q,k

    def slots(self,k,e,n):
        # index, multiplier, k times mass and W-moment, c k^2 times energy
        c,T,B,C,M=self.c,self.T,self.B,self.C,self.M
        for i in range(1,n):
            for l in divs(k):
                a=k//l
                if C[i]>=a:
                    break
                if a%self.H0[i] or (l*B[e])%B[i]:
                    continue
                if c==12 and (i,a)==(1,2):
                    continue
                z=c*(T[i]-2)*l*l//B[i]
                if z>=4*k*k:
                    continue
                yield i,a,C[i]*l,M[i]*l,z

    def four(self,n,e,q,k):
        c,T,B,C,M=self.c,self.T,self.B,self.C,self.M
        opts=list(self.slots(k,e,n))
        bymass=defaultdict(list)
        for r in opts:
            bymass[r[2]].append(r)
        cap=4*k*k-2*c*q*q*(T[n]-2)//B[n]-c*(T[e]-2)//B[e]
        for A,G in reps(opts,2):
            i,I,a,d,v=A
            h,H,b,g,w=G
            if v+w>cap:
                continue
            for Z in bymass.get(k-C[e]-a-b,()):
                j,J,u,m,r=Z
                if slot_key(G)>slot_key(Z) or v+w+r>cap or (M[e]+d+g+m)%k:
                    continue
                trip=(A,G,Z)
                if j<2 or (c==12 and (i+h+j+e)%2):
                    continue
                if any(t[1]%self.H[t[0]] for t in trip if trip.count(t)==1):
                    continue
                yield ((e,k),(i,I),(h,H),(j,J)),n,q

    def ordinary(self,S,n,q,fs=()):
        # S contains signed pairs, starting with E. The O(1) mass joins
        # use only the W-moment modulo 2, the energy and the reciprocal sum.
        e,k=S[0]
        c,T,B,C,M=self.c,self.T,self.B,self.C,self.M
        cost=sum(c*(T[h]-2)*(k//a)**2//B[h] for h,a in S)
        cap=(4*k*k-cost)//2-c*q*q*(T[n]-2)//B[n]
        w0=sum(M[h]*(k//a) for h,a in S)-q*M[n]
        U=k-q*C[n]
        if cap<0:
            return
        opts=[r for r in self.slots(k,e,n) if r[2]<U and r[4]<=cap]
        div=[f for f in divs(k) if f>=4 and (f%2==0 or f in fs)]

        @lru_cache(None)
        def sums(m,floor,t):
            if not m:
                return [()] if t==0 else []
            if not t:
                return []
            if m==1:
                return [(k//t,)] if k%t==0 and k//t>=floor and k//t in div else []
            return [(f,)+a for f in div if f>=floor and 0<t*f-k<=(m-1)*k
                           for a in sums(m-1,f,t-k//f)]

        def done(A,r):
            if any(t[1]%self.H[t[0]] for t in A if A.count(t)==1):
                return
            for ss in sums(6-2*len(A),4,r):
                yield ((n,k//q),)+tuple(t[:2] for t in A),ss

        if w0%(2*k)==0:
            yield from done((),U)
        D=defaultdict(list)
        for t in opts:
            D[t[2],t[3]%(2*k)].append(t)
            if (w0-t[3])%(2*k)==0:
                yield from done((t,),U-t[2])
        for A,G in reps(opts,2):
            if A[4]+G[4]>cap:
                continue
            r=U-A[2]-G[2]
            m=(w0-A[3]-G[3])%(2*k)
            if r<=0:
                continue
            if m==0:
                yield from done((A,G),r)
            for Z in D.get((r,m),()):
                if slot_key(G)<=slot_key(Z) and A[4]+G[4]+Z[4]<=cap:
                    yield from done((A,G,Z),0)

    def gaps(self,tt,lim,sn):
        # t>1/tt, s<=sn/100, clearing multiplier <=lim.
        # In this application R|L, where N/R = t+w_J in lowest terms.
        c,T,B,C=self.c,self.T,self.B,self.C
        assert min(C[-2:])>4*lim**3*(2*tt)**8
        for e in range(len(T)-1):
            ce,be=C[e],B[e]
            X=tt*sn*ce
            for n in range(max(3,e+1),len(T)):
                cn=C[n]
                # C[n+1] can be smaller than C[n].
                if 100*cn>=X:
                    continue
                b=B[n]
                step=b//gcd(b,be)
                for q in range(step,(X-1)//(100*cn)+1,step):
                    a=q*q*be//b
                    if a*a+1>=a*T[n-e]:
                        break
                    d=a*(T[n-e]-2)
                    U=q*cn
                    gs=trace_gcd(d,T[e],be,ce)
                    K=gcd(ce,gs)
                    # l | L*K, k<=4*L*d^2*l^2.
                    if 4*lim**3*d*d*K*K<2*U:
                        continue
                    yield n,e,q,d,gs,K

    def two_free(self,labels,tt,sn):
        # labels give the remaining data, N,R,L, allowed parity of e+j
        # (None for both), largest index among the other signed pairs.
        c,T,B,C,M=self.c,self.T,self.B,self.C,self.M
        lim=max(x[3] for x in labels)
        assert all(L%R==0 for data,N,R,L,par,index in labels)
        lo=min(Q(N,R) for data,N,R,L,par,index in labels)
        hi=max(Q(N,R) for data,N,R,L,par,index in labels)
        for n,e,q,d,gs,K in self.gaps(tt,lim,sn):
            U=C[n]*q
            be=B[e]
            step=lcm(q*self.Hn[n],self.Hn[e])
            mink=max((100*U+sn-1)//sn,
                     isqrt((c*q*q*(T[n]-2)-1)//(B[n]*gcd(c,2)))+1)
            maxk=tt*C[e]-1
            if mink>maxk:
                continue
            for j in range(n-1,0,-1):
                Cx,Cy=C[e],C[j]
                if (lim*K*Cy+Cx)*lo.denominator<lo.numerator*mink:
                    continue
                if (Cy+Cx)*hi.denominator>hi.numerator*maxk:
                    continue
                bj=B[j]
                c0=gs*(T[e]-T[j])
                if 0<lim*abs(c0)<mink:
                    continue
                for data,N,R,L,par,index in labels:
                    if n<=index or (par!=None and (e+j-par)%2):
                        continue
                    if (c0 and abs(c0)*L<mink) or c0%(step//gcd(L,step)):
                        continue
                    first=(N*mink-R*Cx+R*Cy-1)//(R*Cy)
                    last=(N*maxk-R*Cx)//(R*Cy)
                    L0=gcd(L*gs,R*Cx)
                    if last<first or first>L0 or last<1:
                        continue
                    ds=divs(L0)
                    for l in ds[bisect_left(ds,first):bisect_right(ds,last)]:
                        if l*be%bj:
                            continue
                        m=l*l*be//bj
                        if m==1:
                            continue
                        k,r=divmod(R*(Cx+l*Cy),N)
                        if r or k%L or k%l or k%step:
                            continue
                        k0=k//L
                        if c0%k0 or 4*d*d*(m-1)%(be*k0) or (M[e]+l*M[j])%k0:
                            continue
                        if pow(B[n]*(k//q),k.bit_length(),k):
                            continue
                        yield data,n,e,j,q,l,k
