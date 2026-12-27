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


def repeated_trace(a):
    w=a*a+1
    from itertools import combinations_with_replacement as comb,product
    out=[]
    # Coordinates of wX,wY,wZ in N,W,Z before the final sign change.
    M=((a,1,0),(1,-a,0),(0,0,-w))
    for r in (0,w):
        # Triple traces in N,W,Z. All others vanish by orthogonality to
        # the pair-constant subalgebra and the product rule on its complement.
        tr={(0,0,0):w*w,(0,1,1):r*w,(0,1,2):w,(0,2,2):w-r}
        row=[]
        for i,j,k in comb(range(3),3):
            row.append(sum(M[i][x]*M[j][y]*M[k][z]*tr.get(tuple(sorted((x,y,z))),0)
                           for x,y,z in product(range(3),repeat=3)))
        if all(x%w**3==0 for x in row):
            out.append(tuple(x//w**3 for x in row))
    return out


def run():
    full()
    for n in ((1,1,0),(2,1,0)):
        print('Repeated pair with two trace coordinates',n,repeated_trace(n[0]))


if __name__=='__main__':
    run()
