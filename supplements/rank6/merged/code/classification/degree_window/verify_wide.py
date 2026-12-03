"""Extend the dimension window from 100000 to one million, in cubic and quartic degree."""
import os
from pathlib import Path
import subprocess
import tempfile
from sympy import primerange
from paths import HERE
from cubic_window import run as cubic
from cubic_double import emb, I, S
from quartic_window import run_file as quartic
import verify_quartic_600 as Q

def split_prime(A,B,C,conductor):
    for p in primerange(3,2500):
        if p%conductor not in (1,conductor-1) or C%p==0:
            continue
        if all((x**4-A*x**3+B*x*x-C*x+C)%p for x in range(p)):
            return p
    raise AssertionError(('split prime not found',A,conductor))

def classify_quartic(row):
    alpha,P,rr,qq,gi,flips,disc=row
    assert gi and disc==5
    A,B,C=alpha
    if P[0]==875840:
        from quartic_frames import run
        import numpy as np
        rings=run(P,'cyclic5',34,'44')
        assert len(rings)==2
        for dims,a,b,d,mu,tensor in rings:
            N=np.array(tensor).reshape(6,6,6)
            subset=(0,3,4,5)
            assert not any(N[i,j,k] for i in subset for j in subset for k in (1,2))
            assert dims[0]==dims[5] and dims[3]==dims[4]
            assert N[3,3,0]+N[3,3,5]==1 and N[3,3,3]+N[3,3,4]==4
        return
    limit={105920:21,118080:17,177120:38,927360:76}[P[0]]
    group=Q.groups[gi]
    roots=[Q.recip(Q.times(v,Q.val(Q.F(P[0],A)))) for v in Q.roots_cache(alpha)]
    y=Q.sub(roots[0],roots[group[1][0]])
    z=Q.sub(roots[group[0][0]],roots[group[2][0]])
    assert (Q.times(y,y)[0]+Q.times(z,z)[0])*limit>Q.T
    witnesses={c:split_prime(A,B,C,c) for c in range(5,limit,5)}
    print('Trace',P[0],'splitting witnesses',witnesses,flush=True)

def packet_square(p,j):
    return sum((r[0].inv()*(r[0]*r[1].inv()-I)**2 for r in (emb(p),emb(j))),S.zeros(3)).trace()

def main():
    top=1000000
    with tempfile.TemporaryDirectory(prefix='rank6_wide_') as temp:
        scratch=Path(temp)
        def generate(name,arguments):
            exe=scratch/name
            subprocess.run(['c++','-O3','-std=c++17',str(HERE/(name+'.cpp')),'-o',str(exe)],check=True)
            outfile=scratch/(name+'.txt')
            with outfile.open('w') as stream:
                subprocess.run([str(exe),*map(str,arguments)],stdout=stream,check=True)
            return outfile
        units=generate('cubic_units_fast',(top+3,379000))
        cc=cubic(100000,300000,units)
        assert [(p[0],r,sorted(v[0] for v in o)) for p,aux,c,r,o in cc]==[
            (104895,[],[42]),(139860,[],[196,139860]),(197100,[(3,3,4)],[])]
        for p,aux,c,r,o in cc:
            if p[0]==104895:
                assert p[-1]%2 and all(j[-1]%2 for j in o)
            if p[0]==139860:
                assert [packet_square(p,j) for j in sorted(o)]==[S.Rational(12791,2),S.Rational(25523,2)]
        assert cubic(300000,top,units)==[]
        qq=quartic(generate('quartic_norm',(top,39)),100000,top)
        assert sorted(row[1][0] for row in qq)==[105920,118080,177120,875840,927360]
        for row in qq:
            classify_quartic(row)
    print('The cubic and quartic window through',top,'is verified.')
if __name__=='__main__':
    main()
