"""Exact separating certificates for the four conductor-145 frames."""
from math import isqrt
from itertools import product
from verify_quadratic_tenth import frame


CERTIFICATES = {
    (1,2,2,-1,-1,1): (
        0,0,8382528,224784,-465696,0,0,0,0,0,0,0,0,0,0,-32438592,
        -2484000,491472,0,0,-982944,0,0,0,0,349671,485499,51674,265517,
        51674,-72926,452795,-16240,0),
    (1,2,1,1,-2,1): (
        0,0,110976,0,-3264,0,0,-3264,0,0,0,0,0,0,0,-413472,-5280,15104,
        15104,-30208,0,0,0,0,278,4853,6343,950,3479,672,-686,5921,-212,0)
}
dot = frame.dot
pair_indices = [(i,l) for i in range(6) for l in range(i+1)]
moment_indices = [(i,l) for i in range(4) for l in range(i+1)]
vacuum_values = (1,4,1,6)
f_values = (3,12,4)


def mixed_gram(gs,h,v):
    e = (1,0,0,0,0,0)
    gram=[]
    for i,l in pair_indices:
        total = 2*(h[i]+24*v[i])*(h[l]+24*v[l])+1160*v[i]*v[l]
        for delta,a,b in gs:
            if delta:
                numerator = a[i]*a[l]+abs(delta)*b[i]*b[l]
                assert numerator%2==0
                total += numerator//2
            else:
                total += a[i]*a[l]
        total -= e[i]*e[l]+(e[i]+4*v[i])*(e[l]+4*v[l])+1152*v[i]*v[l]
        gram.append(total)
    return gram


def permitted(j,x,gs):
    n=24//j
    for f,(delta,a,b) in zip(f_values,gs):
        u=dot(x,a)
        if not delta:
            if abs(u)>f or n*u%f: return False
        elif delta==1:
            z=dot(x,b)
            if any(abs(u+sign*z)>2*f or n*(u+sign*z)%(2*f) for sign in (-1,1)):
                return False
        else:
            assert delta==-4
            z=dot(x,b)
            if u*u+4*z*z>4*f*f or n*u%(2*f) or n*z%f:
                return False
    return True


def restrictions(gs,h,gram):
    caps=[isqrt(gram[pair_indices.index((i,i))]) for i in range(6)]
    for j in (1,2,3,4,6,8,12,24):
        for x0 in range(2):
            if x0 and j not in (2,6,8):continue
            for a,b,g in product(range(min(6*j,caps[2])+1),
                                 range(min(6*j,caps[3])+1),range(caps[5]+1)):
                z=6*j-a-b
                if not 0<=z<=caps[4]: continue
                twice_x1=j-x0-a*h[2]-b*h[3]-z*h[4]-g
                if twice_x1%2 or not 0<=twice_x1<=2*caps[1]:continue
                x=(x0,twice_x1//2,a,b,z,g)
                if permitted(j,x,gs):yield j,x


def right_side(gram):
    p=vacuum_values
    return gram+[1,1,2]+[2*((24*p[i] if l==0 else 0)-2*p[i]*p[l])
                          for i,l in moment_indices]


def column(j,x,phase,gs):
    y=[j]+[(12//f)*dot(x,gr[1]) for f,gr in zip(f_values,gs)]
    indicators=[0]+[int(x[0]==1 and j==req) for req in (8,2,6)]
    return ([x[i]*x[l] for i,l in pair_indices]+indicators[1:]+
            [2*(phase*y[i]*y[l]-12*indicators[l]*y[i])
             for i,l in moment_indices])


def check():
    _,entries=frame.search((3,4,4,12))
    count=0
    for gs,(h,v,shift) in entries:
        if v!=(0,0,1,1,1,0) or shift:continue
        assert all(z.denominator==1 for z in h)
        h=tuple(map(int,h))
        cert=CERTIFICATES[h]
        gram=mixed_gram(gs,h,v)
        rhs=dot(cert,right_side(gram))
        scores=[]
        for j,x in restrictions(gs,h,gram):
            for phase in ((1,) if x[0] else (-1,1)):
                scores.append(dot(cert,column(j,x,phase,gs)))
        assert min(scores)==0 and rhs in (-19920096,-260352)
        print(h,gs[-1][0],len(scores),min(scores),rhs)
        count+=1
    assert count==4


if __name__=="__main__":
    check()
