"""Exact linear separation at large signed lengths in rank eight.

Default verification uses only Python's standard library and the local
quartic field routines. Option --find writes a fresh list of separating
inequalities using SciPy as a search heuristic. It is not needed to verify
the result. The proof rests solely on integer evaluation of those cuts.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd, isqrt
from pathlib import Path
import json
import sys
from quartic import conductors
from quartic_field import Field, ONE, rays, scale, minus
from quartictracedual import radical, evaluate

# Each triple gives lower bounds on r in units of 10^-5, upper bounds on
# p in units of 10^-2 and an upper bound on the sum of q in units of 10^-2.
RUN = {
    (8,12,24): ((100,400,1100),(25,27,29),67),
    (8,16,16): ((100,200,200),(27,30,30),69),
    (5,8,40): ((30,2,1000),(32,28,36),74),
    (5,12,60): ((300,500,9000),(24,23,28),61),
    (5,24,120): ((15000,19000,28000),(10,11,13),28),
    (5,13,65): ((1500,8000,16000),(19,24,23),56),
    (5,17,85): ((3000,12000,16000),(18,16,27),56),
    (5,21,105): ((9000,20000,26000),(12,17,15),37),
    (5,20,20): ((200,400,400),(27,28,28),68),
    (5,40,40): ((11000,17000,17000),(14,15,15),35),
    (5,15,15): ((3,300,300),(27,34,34),77),
}
B = 10**10
D = B**2
DATA = Path(__file__).with_suffix('.json')
R = range(3)
I = range(16)
q,r,p,y,z = [[tuple(int(j==3*i+k) for j in I) for k in R] for i in range(5)]
e = (0,)*15+(1,)
def add(*v):
    return tuple(map(sum, zip(*v)))
def mul(n,v):
    return tuple(n*x for x in v)
def sub(u,v):
    return add(u,mul(-1,v))

s,t,Q = map(lambda v:add(*v),(p,q,y))
def upper(d,n):
    return isqrt(n*B*B//d)+1

def fields():
    for ds in conductors(60):
        a,b,c=ds
        h=[upper(g,4 if b!=c or g%2==0 or i==0 or a%8==1 else 2)
           for i,g in enumerate(ds)]
        if 2*sum(h)**2 >= (19999*B//10000)**2:
            assert c<=145
            yield ds

class Cuts:
    def __init__(self,ds,active=None):
        self.ds=ds
        self.rows=[]; self.forms=[]
        def lin(u,n=10**4):
            self.rows.append(sub(mul(D,u),mul(n*B,e)))
        # Slack in units of 1/B.
        lin(sub(t,s),0)
        lin(sub(e,mul(4,s)))
        lin(sub(sub(mul(2,t),Q),e))
        lin(sub(sub(e,mul(2,t)),Q))
        lin(sub(Q,e))
        lin(sub(s,e),0)
        for u in q+r+p:
            lin(mul(-1,u),0)
        for sig in (-1,1):
            lin(mul(sig,sub(add(t,*r),e)),100)
            lin(mul(sig,sub(add(Q,*z),e)),1000)
        if active:
            lin(r[2],0)
            lin(z[2],0)
            lin(mul(-1,z[2]),0)
        # A cone is given by sum a_j (v_j x)^2 <= C x / B.
        def cone(a,V,C,n=10**5):
            self.forms.append((tuple(zip(a,V)),add(C,mul(n,e))))
        cone([4],[s],mul(B,add(mul(4,s),t,mul(-1,e))),10**4)
        cone([6],[s],mul(B,add(mul(6,s),t,Q,mul(-2,e))),10**4)

        for i,g in enumerate(ds):
            faithful=ds[1]==ds[2] and i>0
            if faithful and i==2:continue
            def mode(v):
                if faithful:
                    return [mul(-1,v[0]), sub(v[1],v[2])]
                return [sub(mul(2,v[i]),add(*v))]
            A,C,P,Y,Z=map(mode,(q,r,p,y,z))
            if active:
                axis=[k for k in (0,1) if active[k]==i]
                C=[r[k] for k in axis]*2
                Z=[z[k] for k in axis]*2
            def form(h,*pairs):
                V=[];a=[]
                for w,W in pairs:
                    V.extend(W);a.extend([g*w]*len(W))
                cone(a,V,mul(B*h,e))
            def comb(U,V,sign):
                return [add(u,mul(sign,v)) for u,v in zip(U,V)]
            form(gcd(g,4),(1,A),(1,C))
            form(gcd(g,4),(1,Y),(1,Z))
            form(gcd(g,2),(1,P))
            form(4,(1,A),(1,C),(2,P))
            if g%2==0:
                for sign in (-1,1):
                    form(4,(1,comb(A,Y,sign)),(1,comb(C,Z,sign)),(2,P))
                for u in A:
                    for v in Y:
                        for l in (-1,1):
                            for m in (-1,1):
                                w=add(mul(l,u),mul(m,v))
                                cone([g]*len(P),P,sub(mul(2*B,e),mul(isqrt(g*B*B),w)))
            elif faithful and ds[0]%8==5:
                for sign in (-1,1):
                    U,W=comb(A,Y,sign),comb(C,Z,sign)
                    form(2,(1,U),(1,W))
                    form(4,(1,U),(1,W),(2,P))
            else:
                # On the signed minus type kill the dyadic + component.
                if faithful:
                    assert ds==(17,17,17)
                    sign=1
                else:
                    sign=1 if g%8==5 else -1
                U,W=comb(A,Y,sign),comb(C,Z,sign)
                form(4,(1,U),(1,W),(4,P))
                form(4,(1,comb(A,Y,-sign)),(1,comb(C,Z,-sign)))
                for u in U:
                    for l in (-1,1):
                        cone([2*g]*len(P),P,sub(mul(2*B,e),mul(l*isqrt(g*B*B),u)))
    def cut(self,j,V):
        """A valid linear inequality u.x <= 0 with denominator D."""
        if j<0:
            assert 0 < -j <= len(self.rows) and not V
            return self.rows[-j-1]
        if j==0:
            assert len(V)==6
            return add(mul(-8*D,e),*(sub(mul(2*B*v,f),mul(v*v,g))
                        for v,f,g in zip(V,y+z,q+r)))
        forms,C=self.forms[j-1]
        assert len(V)==len(forms)
        return add(mul(-B,C),*(sub(mul(2*a*B*v,f),mul(a*v*v,e))
                     for v,(a,f) in zip(V,forms)))

def le(v,w):
    """Claim v.x > w/B. Test its negation."""
    return sub(mul(D,v),mul(B*w,e))

def eqs(Z,A):
    # |p_i - (Z_i rounded to 1/B) r_i| <= 1/B
    curves=[]
    for U,V in ((Z,r),(A,q)):
        if U:
            for a,b,c in zip(p,V,U):
                curves.append(sub(mul(D,a),mul(B*c,b)))
    return curves

def verify(cuts,w,extra,Z,A):
    terms,ex,eq=w
    assert len(ex)==len(extra) and all(i>=0 for i in ex)
    assert all(type(v)==int for v in ex+eq)
    u=mul(-B*sum(map(abs,eq)),e)
    for v,j,*args in terms:
        assert v>=0 and all(type(a)==int for a in [v,j]+args)
        u=add(u,mul(v,cuts.cut(j,args)))
    for v,row in zip(ex,extra):
        u=add(u,mul(v,row))
    E=eqs(Z,A)
    assert len(eq)==len(E)
    for v,row in zip(eq,E):
        u=add(u,mul(v,row))
    # q,r,p in [0,1], y,z in [-3,3].
    return u[-1]+sum(min(i,0) for i in u[:9])-3*sum(abs(i) for i in u[9:15])>0

@lru_cache(None)
def primitive(ds,M):
    """Positive primitive d-number rays with a strict minimum at zero."""
    K=Field(ds)
    H=10**32
    T=radical(K,H)
    seen={}
    assert 1<=M<=20000
    for W,n in rays(K,M**4,M**4,M**4):
        if W[0]>16*M:continue
        for U in K.orbit(W):
            if U in seen:continue
            G=K.orbit(U)
            if not all(K.sign(minus(V,U))>0 for V in G[1:]):continue
            if any(K.sign(minus(scale(ONE,M),V))<0 for V in G):continue
            assert all(max(map(abs,V))<=16*M for V in G)
            seen[U]=n,tuple(evaluate(V,T) for V in G)
    return H,tuple((U,n,v) for U,(n,v) in sorted(seen.items()))

def rounded(H,v,k,M):
    # Signs at boundaries are immaterial. We use nearest rounding with
    # error at most 1/B, by the radical precision.
    assert 1<=k<=M<=20000
    return tuple((k*x*B+8*H)//(16*H) for x in v)

def possibilities(ds,L,U,T0):
    M=1+max(u*1000//l for u,l in zip(U,L))
    H,classes=primitive(ds,M)
    for W,n,v in classes:
        floor=[(x*B)//(16*H)-1 for x in v[1:]]
        high=min([M]+[u*B*1000//(l*a) for u,l,a in zip(U,L,floor) if a>0])
        for k in range(1,high+1):
            w=rounded(H,v,k,M)
            if any((a-1)*l>=u*B*1000 for a,l,u in zip(w[1:],L,U)):break
            # Since sum r_i > 1-T0/100-10^-8 and p_i = Z_i r_i.
            if min(w[1:])>1:
                bound=sum((u*B*10**8)//(100*(a-1))+1 for a,u in zip(w[1:],U))
                if bound<=(100-T0)*10**6-1:break
            yield w[1:]

def alphas(ds,L,U):
    M=1+max(u*1000//l for u,l in zip(U,L))
    H,classes=primitive(ds,M)
    for W,n,v in classes:
        for k in range(1,M+1):
            w=rounded(H,v,k,M)
            if w[0]-1>=B:break
            if any((a-1)*l>=u*B*1000 for a,l,u in zip(w[1:],L,U)):break
            yield w[1:]


SMALL = {
    (8,12,24):(1000,9000,10000),
    (8,16,16):(1000,2500,2500),
    (5,8,40):(500,1000,5000),
    (5,12,60):(15000,5000,14000),
    (5,20,20):(1500,9000,9000),
    (5,15,15):(6000,7000,7000)
}

def split_alphas(ds):
    M=80
    H,classes=primitive(ds,M)
    for W,n,v in classes:
        for k in range(1,M+1):
            w=rounded(H,v,k,M)
            if w[0]-1>=B or max(w[1:])-1>=M*B:break
            yield w[1:]

def main(find=False):
    if find:
        from quarticsignedequalnorm_find import Oracle
    data={} if find else json.loads(DATA.read_text())
    totals=Counter()
    assert set(RUN)<=set(fields())
    for ds in fields():
        key=','.join(map(str,ds))
        cuts=Cuts(ds);counts=Counter(fields=1)
        if find:
            oracle=Oracle(cuts)
            data[key]=[]
        records=data[key]
        def prove(extra=(),Z=(),A=(),optional=False):
            if find:
                item=oracle.certificate(extra,Z,A)
                records.append(item)
            item=records[counts['tests']]
            counts['tests']+=1
            if optional and item is None:return False
            assert item is not None and verify(cuts,item,extra,Z,A),(ds,Z,A,extra)
            return True
        if ds not in RUN:
            prove()
        else:
            L,U,T0=RUN[ds]
            prove([le(mul(-1,t),-T0*B//100)])
            for i in R:
                prove([le(r[i],L[i]*B//100000)])
                prove([le(mul(-1,p[i]),-U[i]*B//100)])
            for Z in possibilities(ds,L,U,T0):
                counts['Z']+=1
                if prove(Z=Z,optional=True):continue
                counts['open']+=1
                lower=SMALL[ds]
                for i in R:
                    prove([le(q[i],lower[i]*B//100000)],Z)
                for A in alphas(ds,lower,U):
                    counts['alpha']+=1
                    prove(Z=Z,A=A)
        axes=(0,) if ds[1]==ds[2] else R
        for pair in combinations_with_replacement(axes,2):
            counts['pair']+=1
            cuts=Cuts(ds,pair)
            if find:oracle=Oracle(cuts)
            if (ds,pair)!=((5,8,40),(0,1)):
                prove()
            else:
                for i in R:
                    prove([le(q[i],B//200)])
                    prove([le(mul(-1,p[i]),-2*B//5)])
                for A in split_alphas(ds):
                    counts['other']+=1
                    prove(A=A)
        assert len(records)==counts['tests']
        print(ds,dict(counts),flush=True)
        totals.update(counts)
        if find:DATA.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print(dict(totals))

def run():
    main()

if __name__=='__main__':
    main('--find' in sys.argv)
