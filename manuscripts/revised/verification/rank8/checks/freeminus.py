"""A full negative orbit with the nontrivial pointed associator."""
from freefour import (ONE, Q, basis, signed, rotations, fourier_num, plus,
                      minus, scale, root, Counter)


def full():
    counts=Counter()
    answer=Counter()
    for H in signed():
        K=H.K
        if len(set(K.orbit(H.w)))!=4:continue
        if any(d*x>4 for d,x in zip(K.ds,H.squares)):continue
        for B,C in basis(H,True):
            counts['bases']+=1
            for e in rotations(H,H,B):
                counts['means']+=1
                u=sum(root(Q(4,d)-a) for a,d in zip(H.squares,K.ds))
                if u<Q(4,5):
                    assert K.sign(minus(H.w,scale(ONE,20)))>0
                    answer[K.ds,'S']+=1
                    continue
                assert K.ds==(5,8,40) and sum(r*r for r in e)==2
                z=scale(ONE,2)
                for x,r in zip(B,e):z=plus(z,scale(x,r))
                y=K.mul(H.adj,z)
                assert all(d*a==4*32*H.n**2
                           for d,a in zip(K.ds,fourier_num(K,y)))
                assert K.sign(minus(H.w,scale(ONE,1000)))>0
                answer[K.ds,'2S+V']+=1
    print('Negative quartic orbit',sorted(counts.items()))
    print('Excluded by the other four positions',sorted(answer.items()))


def ternary(total,weights=(1,3,3,3,6,3,1,3,3,1)):
    from math import isqrt
    if not weights:
        if not total:yield ()
        return
    w,*tail=weights
    lim=isqrt(total//w)
    for c in range(-lim,lim+1):
        for rest in ternary(total-w*c*c,tail):
            yield (c,)+rest


def ternary_forms(n):
    from itertools import combinations_with_replacement as comb, product, permutations
    t=sum(x*x for x in n)
    forms=set()
    for A in ternary(6+4*t):
        a,b,c,d,e,f,g,h,i,j=A
        if (a+d+f,b+g+i,c+h+j)!=tuple(2*x for x in n):continue
        T=dict(zip(comb((1,2,3),3),A))
        def C(i,j,k):
            return int(i==j) if not k else T[tuple(sorted((i,j,k)))]
        def m(i,j,x,y):
            return sum(C(i,j,l)*C(x,y,l) for l in range(4))
        if any(m(i,j,k,l)!=m(i,k,j,l) for i,j,k,l in product((1,2,3),repeat=4)):continue
        if any(sum(n[i-1]*n[j-1]*C(i,j,k) for i,j in product((1,2,3),repeat=2))!=t*n[k-1]
               for k in (1,2,3)):continue
        forms.add(min(tuple(C(p[i],p[j],p[k])*s[i]*s[j]*s[k]
                            for i,j,k in comb(range(3),3))
                      for p in permutations((1,2,3)) for s in product((-1,1),repeat=3)
                      if tuple(n[i-1]*x for i,x in zip(p,s))==n))
    return sorted(forms)


def run():
    full()
    for n in ((1,1,0),(2,1,0)):
        print('Repeated pair with two trace coordinates',n,ternary_forms(n))


if __name__=='__main__':
    run()
