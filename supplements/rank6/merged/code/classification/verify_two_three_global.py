"""The joint Gram and twist conditions for two rational codegree-three rows."""
from itertools import product


def run():
    exceptional=[]
    count=0
    for t,k,l,m,n in product(range(-2,3),repeat=5):
        a,c=1-t-k-l,1-t-m-n
        v,w=(1,1,a,t,k,l),(1,1,t,c,m,n)
        h,j=sum(x*x for x in v),sum(x*x for x in w)
        d=sum(x*y for x,y in zip(v,w))
        bounds=((9-h,9-j,-d),(9+3*a-2*h,9+3*c-2*j,3*t-2*d),
                (9-3*a,9-3*c,-3*t))
        if any(min(x,y)<0 or x*y<z*z for x,y,z in bounds):
            continue
        count+=1
        def saturated(size,diagonal,left,right):
            return (size<9 and 2*(3*diagonal-size)==size-9
                    and max(left,right)<=1 and left+right>=0)
        if not (saturated(h,a,k,l) or saturated(j,c,m,n)):
            exceptional.append((v,w))
    assert count==17 and exceptional==[((1,1,1,0,0,0),(1,1,0,1,0,0))]
    print('Joint Gram conditions yield sixteen saturated patterns and one equal-residue contradiction.')


if __name__=='__main__':
    run()
