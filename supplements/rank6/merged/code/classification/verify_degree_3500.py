"""Higher-degree spectra at 1650 < D <= 3500. Uses the same exact packet sieves as the preceding window."""
from math import isqrt
from sympy import factorint
from verify_cubic_600 import cubic_packets,filter_rows,unit_gram,ceiling
from verify_quartic_gap import scaled_spectra
from verify_quartic_600 import field_sieve,moment_sieve,partitions,root_interval,times,val,recip,groups,sub,plus,T
from fractions import Fraction

def cubic():
    packets,info=cubic_packets(3500)
    raw={p:v for p,v in packets.items() if not ceiling(p,1650)}
    output=filter_rows(raw,info);surv=[]
    for p,aux,c,h,rational,others in output:
        # A product of two cyclic cubic fields has square trace discriminant.
        for other in others:
            assert isqrt(other[2]*p[2])**2 != other[2]*p[2]
        if rational:
            _,_,ok=unit_gram(p,aux,c,h)
            if ok:surv.append((p,tuple(rational)))
    assert surv==[((2324,14896,21952),((4,28,28),(7,7,28)))]
    print('The only further cubic spectrum is of conductor seven and trace 2324.')

def quartic():
    entries=field_sieve(moment_sieve(scaled_spectra(1650,3500,40)))
    expected={1920:((1920,44544,294912,589824),((4,4),)),
              2240:((2240,55552,401408,802816),((4,4),)),
              2610:((2610,55100,315375,525625),((5,5),)),
              2880:((2880,134400,1024000,2048000),((4,4),)),
              3200:((3200,64000,409600,819200),((4,4),))}
    assert len(entries)==5
    assert {p[0]:(p,tuple(rr)) for a,p,rr,qq,gi,flip,disc in entries}==expected
    for alpha,p,_,_,gi,_,_ in entries:
        if p[0] not in (2240,3200):continue
        assert gi and set(partitions(alpha).values())=={8}
        group=groups[gi]; rr=[recip(times(a,val(Fraction(p[0],alpha[0])))) for a in root_interval(alpha)]
        y=sub(rr[0],rr[group[1][0]]);z=sub(rr[group[0][0]],rr[group[2][0]])
        low=plus(times(y,y),times(z,z))[0]
        prime=7 if p[0]==2240 else 5
        assert factorint(p[-1])[prime]==2 and low*8*prime>T
    print('The faithful quartic conductor cannot accommodate the ramification required at traces 2240 and 3200.')

if __name__=='__main__':
    cubic()
    quartic()
