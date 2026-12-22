"""Short signed rows at eight and sixteen for the two ordinary eights."""
from quarticlongtwo import F,case,Path,json,product

def grid(K,z):
    for j,v in enumerate(z):
        M=K.A if j%2==0 else K.V
        a,b=((1,2),(1,1),(2,2))[j//2]
        K.eq(M[a][b],F(v,8*a))

def extend(z):
    if not z:
        yield from product(range(-8,9,2),repeat=2)
        return
    assert len(z) in (2,4)
    k=len(z)//2
    h=8*k
    x,y=k*z[0],k*z[1]
    c=2 if k==1 else 6
    for a in range(-h,h+1,2):
        if 2*(4+x*x+a*a)+(h-4-x-a)**2>2*h*h:continue
        if k==2 and (h-4-x-a-(4-z[0]-z[2]))%4:continue
        for b in range(-h,h+1,2):
            if (h-4*c-y-b)%4:continue
            if 2*(4*c*c+y*y+b*b)+(h-4*c-y-b)**2>2*h*h:continue
            yield z+(a,b)

def cases(z,detail=False):
    if not detail:
        K=case(10,8,8,8,F(1,2))
        grid(K,z)
        yield K
    else:
        for b in ((1,1),(1,3),(2,2)):
            for m in (8,-16,0):
                if m==-16 and b==(2,2):continue
                K=case(10,8,8,8,F(1,2) if m else F(8,9),m,b)
                grid(K,z)
                yield K

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=iter(json.loads(Path(__file__).with_suffix('.json').read_text()))
    counts=[0]*4
    def verify(z):
        for w in extend(z):
            c=next(data)
            if c is not None:
                K,=cases(w)
                assert K.verify(c),w
                counts[len(z)//2]+=1
            elif len(w)<6:verify(w)
            else:
                for K in cases(w,True):
                    assert K.verify(next(data)),w
                    counts[3]+=1
    verify(())
    assert next(data,False) is False
    print('Signed grid at 8 and 16',counts,sum(counts))

if __name__=='__main__':run()
