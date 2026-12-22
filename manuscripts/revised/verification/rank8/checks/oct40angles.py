"""Small direction list at 20, in the proof for row 10 at 40."""
from itertools import product
if not __debug__:
    raise RuntimeError('Enable assertions.')

def directions():
    # w=b sqrt(5) + T6 (u+v phi), residue 1 at two.
    out=[]
    for b,u,v in product(range(1,20),range(-43,44),range(-43,44)):
        if not (u or v):continue
        if (b+v)%2!=1 or (u+v)%2:continue
        s=u*u+v*v;t=v*v+2*u*v
        x=5*b*b-3*s+t;y=s-2*t
        if abs(x*x+x*y-y*y) not in (1,5,25,125):continue
        # Each relative pair satisfies |w w'| > 30 (w^2+w'^2) / 901.
        # Here L = w w' = x+y phi and w^2+w'^2 = 2(10 b^2-L).
        # Test (901 L)^2 - (60 (10 b^2 - L))^2 totally positive.
        z=x-10*b*b
        i=901**2*(x*x+y*y)-60**2*(z*z+y*y)
        j=901**2*(2*x*y+y*y)-60**2*(2*z*y+y*y)
        if 2*i+j<=0 or i*i+i*j-j*j<=0:continue
        out.append((b,u,v))
    return out
def run():
    assert directions()==[]
    print("No mixed directions.")


if __name__=='__main__':
    run()
