"""Quartic positive projection at the prime two. Coordinates 1,phi,y,phi*y."""
from itertools import product

E, F, Y, T = I = tuple(tuple(int(i==j) for i in range(4)) for j in range(4))


def dot(x, z):
    return x[0]*z[0]+x[1]*z[1]+x[2]*z[2]+x[3]*z[3]


def add(x, z, a=1):
    return tuple(i+a*j for i,j in zip(x,z))


def phi(x):
    a,b,c,d=x
    return b,a+b,d,c+d


def field(k):
    # 0 split, 1 unramified, -1, +-2 biquadratic,
    # 4 and +-8 cyclic ramified.
    if k==0:
        yy=Y
    elif k==1:
        yy=add(F,Y,-1)
    elif abs(k)<=2:
        yy=(k,0,0,0)
    else:
        yy=(k//2,k//4,0,0)
    table=(I,tuple(map(phi,I)),(Y,T,yy,phi(yy)),(T,phi(T),phi(yy),phi(phi(yy))))
    def mul(x,z):
        return tuple(sum(x[i]*z[j]*table[i][j][t] for i,j in product(range(4),repeat=2))
                     for t in range(4))
    def act(g,x):
        return tuple(sum(x[i]*g[i][j] for i in range(4))%256 for j in range(4))
    cy=add(E if k==0 else (0,0,0,0),Y,-1)
    if k==1:
        cy=add(cy,E,-1)
    conj=(E,F,cy,phi(cy))
    sy=Y if abs(k)<=2 else add(T,Y,-1)
    if k==1:
        # Solve y'^2+y'=1-phi with y'=y+phi in residue.
        sy=add(Y,F)
        for i in range(1,8):
            err=add(add(add(mul(sy,sy),sy),F),E,-1)
            assert all(a%(1<<i)==0 for a in err)
            sy=tuple(a-(b%(2<<i)) for a,b in zip(sy,err))
    sig=(E,add(E,F,-1),sy,add(sy,phi(sy),-1))
    group=(I,conj,sig,tuple(act(sig,x) for x in conj))
    assert len(set(tuple(act(g,x) for x in I) for g in group))==4
    for g in group:
        for i,j in product(range(4),repeat=2):
            assert act(g,table[i][j])==act(I,mul(g[i],g[j]))
    sq=conj if k==1 or abs(k)>2 else I
    assert all(act(sig,act(sig,x))==act(sq,x) for x in I)
    tr=tuple(sum(g[j][0] for g in group)%256 for j in range(4))
    return table,group,tr


def mv(B,x):
    return dot(B[0],x),dot(B[1],x),dot(B[2],x),dot(B[3],x)


def choices(k,c):
    table,G,tr=field(k)
    r=1<<c
    n=4*r
    weak=k==-1  # permits a negative pair of discriminant 12
    counts=[0,0,0]
    # Solve one primitive linear equation instead of trying all four entries.
    xs=list(product(range(n),repeat=3))
    ys=list(product(range(4),repeat=4))
    for v in product(range(max(n,8)),repeat=3):
        H=(3*r,)+v
        if not any(a%2 for a in H):
            continue
        diff=[add(mv(g,H),H,-1) for g in G[1:]]
        if any(a%2 for z in diff for a in z):
            continue
        B=tuple(mv(row,H) for row in table)
        def anisotropic_test():
            for y in ys:
                w=mv(B,y)
                if dot(y,w)%8==0 and any(a%2 for a in w):
                    return False
            return True
        if not anisotropic_test():
            continue
        counts[0]+=1
        j=next(j for j,x in enumerate(H) if x%2)
        f=pow(H[j],-1,n)
        def candidates(value,square,mod):
            for abc in xs:
                u=abc[:j]+(0,)+abc[j:]
                a=((value*r-dot(u,H))*f)%n
                x=abc[:j]+(a,)+abc[j:]
                if dot(x,tr)%4 or any(dot(x,b)%mod for b in diff):
                    continue
                y=mv(B,x)
                if (dot(x,y)-square*r)%n:
                    continue
                x2=tuple(sum(x[i]*x[j]*table[i][j][t] for i,j in product(range(4),repeat=2))
                         for t in range(4))
                if all(dot(x2,b)%(n//2)==0 for b in diff):
                    yield x,y
        def has_frame():
            Z=list(candidates(1,1,n))
            if not Z:
                return False
            W=list(candidates(0,1,n//2 if weak else n))
            if not W:
                return False
            A=list(candidates(0,2,n))
            if not A:
                return False
            counts[1]+=1
            if k==0:
                for pool,residue in ((Z,E),(W,E),(A,(0,0,0,0))):
                    assert all(tuple(t%2 for t in x)==residue for x,_ in pool)
            if abs(k) in (2,8) and c==1:
                # The extra residue tests depend only on x,v,h modulo four.
                # Keep the full modulus for testing the cross terms.
                valid=set()
                for x,z in Z:
                    ws=[(v,t) for v,t in W if dot(z,v)%n==0]
                    hs=[h for h,_ in A if dot(z,h)%n==0]
                    if not ws or not hs:
                        continue
                    x4=tuple(i%4 for i in x)
                    for v,t in ws:
                        v4=tuple(i%4 for i in v)
                        for h in hs:
                            if dot(t,h)%n==0:
                                valid.add((x4,v4,tuple(i%4 for i in h)))
                for x,v,h in valid:
                    assert all((i+j-k0)%2==0 for i,j,k0 in zip(x,h,E))
                    v2=tuple(sum(v[i]*v[j]*table[i][j][t] for i,j in product(range(4),repeat=2))
                             for t in range(4))
                    f2=mv(B,v2)
                    assert dot(f2,x)%4==2 and dot(f2,h)%4==0
                return bool(valid)
            for _,z in Z:
                L=[y for x,y in W if dot(z,x)%n==0]
                if L and any(dot(z,x)%n==0 and any(dot(x,y)%n==0 for y in L)
                             for x,_ in A):
                    return True
            return False
        if has_frame():
            counts[2]+=1
            if k==0:
                assert c==2
            else:
                assert abs(k) in (2,8) and c==1 and H[2]%2==H[3]%2==0
    return tuple(counts)


def run():
    for k in (0,1,-1,2,-2,4,8,-8):
        print("two fixed, local",k,tuple(choices(k,c) for c in range(3)))


if __name__=="__main__":
    run()
